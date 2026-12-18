from astropy.table import Table
import numpy as np
import matplotlib.pylab as pl
import os
import shutil
import math
from casatools import synthesisutils, msmetadata, image, imager, ms
su = synthesisutils()
msmd = msmetadata()
ia = image()
im = imager()   
ms_tool = ms()


###############################################################################################################################
# HELPER FUNCTIONS - Created to abstract functionality; can be reintegrated if desired
# These attempt to use CASA toolkit functionality when possible; when calculations are made by hand, this is intentional
# for speed purposes or to avoid unnecessary I/O due to CASA's constraints on forcing some functions to only run on files
# instead of directly on numpy arrays.
###############################################################################################################################

###############################################################################################################################
# Calculate gridded imaging weights from gridded data weights (gwgts_init) and their square (gwgts_init_sq)
# In Briggs thesis nomenclature (Section 3.2), I calculate density weights D_u,v from data weights w_u,v and return 
# the imaging weights W_u,v = D_u,v * w_u,v (no taper weights T_u,v, although we could add those later)
# 'corr_factor_grid' is the precalculated briggsbwtaper grid (default of 1 means no briggsbwtaper)
# Additionally, I calculate the effect on sensitivity of the density weights and return this factor (sens_factor)
# See https://open-bitbucket.nrao.edu/projects/CASA/repos/casa6/browse/casatools/src/code/synthesis/TransformMachines2/BriggsCubeWeightor.cc
# for the corresponding CASA weighting code
###############################################################################################################################

def weight(gwgts_init, gwgts_init_sq, robust, corr_factor_grid=1):
    # classic f_sq from the normal Briggs robust formula
    f_sq = ((5*10**(-robust))**2)/(np.sum(gwgts_init_sq)/np.sum(gwgts_init))
    
    # gridded robust density weights calculation, including the briggsbwtaper correction (if corr_factor_grid is populated)
    robust_wgts = 1/(1+gwgts_init/corr_factor_grid*f_sq)
    mask = (gwgts_init <= 0)
    robust_wgts[mask] = 0.

    # Calculate the gridded imaging weights - approximation made here that we're not following the normal process of
    # degridding the robust weights, multiplying by the ungridded data weights, then regridding the imaging weights.
    # This should be equivalent in all ALMA use cases and is a valid approximation for the purposes of imageprecheck
    imaging_wgts = robust_wgts*gwgts_init

    # quantity used in Briggs eq 3.5 for sensitivity calculation
    sens_wgts = robust_wgts**2*gwgts_init

    # Briggs eq 3.5 to determine sensitivity ratio to natural weighting
    sens_factor = np.sqrt(np.sum(sens_wgts)*np.sum(gwgts_init)) / np.sum(imaging_wgts)

    return imaging_wgts, sens_factor


###############################################################################################################################
# FFT gridded total weights (aggregated imaging weight density grids) to make numpy array psf
###############################################################################################################################

def make_psf_from_weights(total_weights):
    # FFT weights with appropriate fftshifts
    # I suspect that there may be a half-pixel shift offset issue with this step, regarding the numpy and CASA definitions
    # of centering data. np.abs() instead of np.real() takes care of this, but is a kludge currently
    psf = np.abs(np.array([np.fft.fftshift(np.fft.fft2(np.fft.fftshift(total_weights))).T]).T)

    # Normalize PSF
    psf /= np.max(psf)

    return psf


###############################################################################################################################
# Use imager tools to fit a synthesized beam to the psf_array
# I utilize the temp_psf_file as a scratch file to shove the the psf_array into, since CASA requires a .psf file
# This is faster and more convenient than constructing a .psf from scratch each time (no coordsys required)
# The temp_psf_file is permanently altered by this function, which we explicitly don't care about
# It is also intentionally left on disk, for reuse
###############################################################################################################################

def fit_psf(psf_array, temp_psf_file):
    # Open psf file, insert our psf array, then close
    ia.open(temp_psf_file)
    ia.putregion(pixels=psf_array)
    ia.close()

    # Fit the psf
    psf_params = im.fitpsf(psf=temp_psf_file)

    return psf_params


###############################################################################################################################
# Retrieve the gridded (data) weights from an individual ms for a specific set of field, spws, and imaging parameters
# An imager instance is created in this function and if psf_file is set, a (dummy) psf file is created for later use in fitting the psf to the gridded weights
###############################################################################################################################

def retrieve_weights_and_sens(ms, moswt, spw, npix_x, npix_y, cell_x, cell_y, psf_file=None, inOneGo=True):
    # Get the desired data

    def _angle_to_rad(angle_rec):
        val = float(angle_rec['value'])
        unit = str(angle_rec.get('unit', 'rad')).lower()
        if unit.startswith('rad'):
            return val
        if unit.startswith('deg'):
            return np.deg2rad(val)
        return val

    def _fields_for_obs_id(obs_id_local):
        """Return unique FIELD_ID values for one OBSERVATION_ID via scan mapping."""
        try:
            scans = msmd.scannumbers(obsid=int(obs_id_local))
        except Exception:
            scans = []

        if scans is None or len(scans) == 0:
            return []

        fields = set()
        for scan in scans:
            try:
                # Restrict to this obsid to avoid cross-obs contamination.
                fids = msmd.fieldsforscan(int(scan), False, int(obs_id_local), -1)
            except Exception:
                fids = []
            if fids is not None:
                fields.update(int(x) for x in fids)

        return sorted(fields)


    def _closest_target_field_to_mosaic_center(msname,fields=None):

        if fields is None:
            return None

        ras = []
        decs = []
        for fid in fields:
            d = msmd.phasecenter(fid)
            ras.append(_angle_to_rad(d['m0']))
            decs.append(_angle_to_rad(d['m1']))

        ras = np.array(ras)
        decs = np.array(decs)

        x = np.cos(decs) * np.cos(ras)
        y = np.cos(decs) * np.sin(ras)
        z = np.sin(decs)
        xc = np.mean(x)
        yc = np.mean(y)
        zc = np.mean(z)

        ra_c = np.arctan2(yc, xc)
        dec_c = np.arctan2(zc, np.sqrt(xc**2 + yc**2))

        cossep = (
            np.sin(decs) * np.sin(dec_c)
            + np.cos(decs) * np.cos(dec_c) * np.cos(ras - ra_c)
        )

        best_idx = int(np.argmax(cossep))
        central_field = int(fields[best_idx])

        return central_field




    # if there are multiple obsIDs, we need to handle them separately:
    msmd.open(ms)
    try:
        obs_ids = list(range(int(msmd.nobservations())))
    except Exception:
        obs_ids = [0]

    # get all target field IDs as backup
    target_ids = []
    for intent_expr in ("OBSERVE_TARGET#ON_SOURCE", "*TARGET*"):
        ids = msmd.fieldsforintent(intent_expr, False)
        if ids is not None:
            target_ids.extend([int(x) for x in ids])
    target_ids = sorted(set(target_ids))

    gwgts_list = []
    sens_list = []
    fctr_list = []

    # Natural sensitivity is needed for every OBSID regardless of inOneGo.
    for obsID in obs_ids:

        obs_field_ids = _fields_for_obs_id(obsID)
        if len(obs_field_ids) == 0:
            obs_field_ids = target_ids

        # Use the TARGET field closest to the target-mosaic center as phasecenter.
        fctr = _closest_target_field_to_mosaic_center(ms,fields=obs_field_ids)
        fctr_list.append(fctr)

        # first select single field for sensitivity (apply nyquist factor later for mosaics)
        im.selectvis(vis=ms, field=fctr, spw=spw, observation=obsID)
    
        im.defineimage(nx=npix_x, ny=npix_y, cellx=cell_y, celly=cell_y, mode='mfs', phasecenter=fctr)
        im.weight("uniform") # this is necessary to fill the weight grid; must be anything other than natural to trigger

        # these weights are already good for moswt=True and inOneGo=False.
        # For one field, they are also good for moswt=False.
        if inOneGo==False and ((moswt==True) or (moswt==False and len(obs_field_ids)==1)):
            gwgts = np.squeeze(im.getweightgrid())

        # now the natural sensitivity for this field
        im.weight("natural")
        nat_sens = im.apparentsens()[1] # Second array element is the actual sensitivity in Jy/bm 
        sens_list.append(nat_sens)

        # if moswt=False, inOneGo=False, and the OBSID contains multiple fields,
        # obtain a weight grid for all fields in that OBSID.
        if inOneGo==False and moswt==False and len(obs_field_ids)>1:
            im.close()
            im.selectvis(vis=ms, field=obs_field_ids, spw=spw, observation=obsID)
            im.defineimage(nx=npix_x, ny=npix_y, cellx=cell_y, celly=cell_y, mode='mfs', phasecenter=fctr)
            im.weight("uniform")
            gwgts = np.squeeze(im.getweightgrid())

        if inOneGo==False:
            gwgts_list.append(gwgts)

            if psf_file and obsID == obs_ids[-1]:
                im.makeimage(type='psf', image=psf_file)
            else:
                im.close()
        else:
            im.close()

    if inOneGo==True:
        # CASA inOneGo=True combines all selected OBSIDs into one weight-density grid.
        if moswt==False:
            im.selectvis(vis=ms, field=target_ids, spw=spw)
            phasecenter_field = target_ids[0] if target_ids else fctr_list[0]
        else:
            im.selectvis(vis=ms, field=fctr_list, spw=spw)
            phasecenter_field = fctr_list[0]

        im.defineimage(nx=npix_x, ny=npix_y, cellx=cell_y, celly=cell_y,
                       mode='mfs', phasecenter=phasecenter_field)
        im.weight("uniform")
        gwgts_list = np.squeeze(im.getweightgrid())

        # Combine natural sensitivities from each OBSID in quadrature.
        sens_list = 1/np.sqrt(np.sum(np.array(sens_list)**(-2)))

        if psf_file:
            im.makeimage(type='psf', image=psf_file)
        else:
            im.close()

    return gwgts_list, sens_list


###############################################################################################################################
# Make the correction factor grid for briggsbwtaper based on the fractional bandwidth
# See https://open-bitbucket.nrao.edu/projects/CASA/repos/casa6/browse/casatools/src/code/synthesis/TransformMachines2/BriggsCubeWeightor.cc
# for how this is done in the existing CASA code.
# Briggbwtaper memo also explains the rationale behind the math (pdf attached to ticket)
###############################################################################################################################

def create_briggsbw_grid(npix_x, npix_y, frac_bw):
    # Create a grid that shows uvdistance from center in units of cells
    uvdist_grid = np.sqrt(np.add.outer(np.arange(-(npix_x/2.), (npix_x/2.), 1)**2, np.arange(-(npix_y/2.), (npix_y/2.), 1)**2))

    # r_nu from memo, calculated using fractional bandidth
    r_nu_grid = frac_bw*uvdist_grid

    # calculate the correction factor from r_nu, including the transition zone
    corr_factor_grid = r_nu_grid + 0.5
    transition_grid = (4-r_nu_grid)/(4-2*r_nu_grid)
    corr_factor_grid[corr_factor_grid<1.5] = transition_grid[corr_factor_grid<1.5]

    return corr_factor_grid




###############################################################################################################################
# MAIN CODE - An imageprecheck function that is imported and used by the testing script
# Currently it relies on a dictionary of inputs, which are described inline below. 
# It returns the values in the hifa_imageprecheck table, and additionally (optionally) plots a robust tradeoff curve
# Currently the prototype does not utilize a uvtaper or attempt to match a target beam, but this would be straightforward to
# implement if the functionality is desired in the future.
###############################################################################################################################

def imageprecheck(context, plot=False):
    ###########################################################################################################################
    # Set all of the relevant parameters (in this cast through a dictionary, but see below for individual recommendations for
    # implementation in the pipeline).
    ###########################################################################################################################

    # List of measurement sets being considered; should be in PL context already
    vis = context['vis']
    inOneGo = context.get('inOneGo', True)

    # Target field for rep target
    # In the case of a mosaic, this should be the single field located closest to the psfphasecenter
    # This may be in PL context already, but may need to be calculated explicity for the mosaic case
    # It should be passed as an integer rather than a string, to ensure correct behavior of im.defineimage()
    moswt = context['moswt']

    # The number of pointings in the mosaic (1 for single field cases)
    # This is used to estimate the total sensitivity for a mosaic (assuming a 'normal' shape and Nyquist spatial sampling)
    n_pointings = context['n_pointings']

    # A list of all spws, as a string (i.e. CASA spw selection format); should be in PL context already
    # I assume that the spw ids, etc. are shared across the EBs/MS's in the 'vis' list
    spw_ids = context['spw_ids']

    # The representative spectral window number, as a string; should be in PL context already
    rep_spw = context['rep_spw']

    # The fractional bandwidth of the representative spw
    # Will need to be calculated using existing information
    # This will replicate current behavior of briggsbwtaper, but in the future we may want to use the aggcont bw
    # if tclean is modified to allow for a selection of frac_bw (such that the aggcont beam is matched)
    frac_bw = context['frac_bw']

    # The image size in X and Y. Currently this is estimated using im.advise(). I would suggest that we move toward an
    # explicit calculation ourselves from existing contextual metadata, as this should be straightforward.
    npix_x = context['npix_x']
    npix_y = context['npix_y']

    # The cell size, which is needed in X and Y for the imager, but we always use symmetric. This is also currently
    # estimated by im.advise, but I think we should implement our own calculation with contextual metadata.
    cell = context['cell']
    cell_x = cell
    cell_y = cell

    # A list of the robust values to be tested. With the speed improvements here, we can make this much more smooth than
    # the previous coarse set of tested values. We may also consider expanding to allow values below 0 (at least for plotting).
    # For the current behavior, this would be hardcoded as [0., 0.5, 1., 2]
    robusts = context['robusts']

    # Bandwidth used for Sensitivity (for RepBW) [units MHz]
    BufS = context['BufS']

    # Effective channel width of the RepSPW [units MHz]
    eff_chan_width = context['eff_chan_width']

    # PI requested min/max angular resolution [units arcsec]
    min_AR = context['min_AR']
    max_AR = context['max_AR']

    # PI requested sensitivity [units mJy/bm]; Note that currently imageprecheck uses Jy/bm for everything
    goal_sens = context['goal_sens']



    ###########################################################################################################################
    # RECIPE OVERVIEW:
    #
    # General steps:
    # 1. Determine the specific data we will operate on
    # 2. Determine imaging parameters (currently input to the function, but will require new heuristics in the PL, or im.advise)
    # 3. Make a dummy temp psf file
    #
    # RepBW steps: 
    # 4. Get weights for a single channel in the repSPW for each MS and put into a list
    #    In this step, also calculate the single channel, single pointing natural weighting approximate sensitivity, putting 
    #    into a list
    # 5. Make the correction factor grid for briggsbwtaper
    # 6. Loop over robust values; for each value, briggs weight the individual MS weights and aggregate into the total weights
    #    For each MS, additionally calculate a sensitivity ratio of the briggs robust weighting : natural weighting
    #    Use the total weights to calculate the psf and fit - this is the repBW PSF result
    # 7. Use the list of briggs robust sensitivity ratios and list of natural weighting sensitivities to calculate an overall
    #    estimated sensitivity at the repBW. A correction is applied for mosaics, assuming Nyquist sampling for pointings.
    # 
    # AggCont steps: (repeat 4-7, but use one channel from each spw and weight each spw appropriately by its bw)
    #
    # Reporting steps:
    # 8. Print out info in imageprecheck (beam size and sensitivity for each choice of robust)
    # 9. Make a tradeoff curve plot
    # 
    # 10. Cleanup to make sure nothing stays open
    ###########################################################################################################################


    
    ###########################################################################################################################
    # Step 1: Determine the channel for each spw that will be used to represent that spw in the overall gridded weights.
    # Nominally this is the central channel of the spw. Currently I use the msmd tools to get relevant info, but I'm sure this
    # can be done more efficiently with data in pipeline context.
    # We need to determine if this channel is flagged, and if so, use a different channel
    # Note that we need to investigate how well this method performs at low frequencies with high fractional bandwidths
    # It may be the case that in those situations we would want to examine 3 channels (start mid end) instead of only 1
    ###########################################################################################################################

    # Make the explicit assumption that each ms shares the same number of channels for a given spw; we may need to approach
    # this differently in the future or if the spw numbers are mixed across ms's
    msmd.open(vis[0])
    nchan_repspw = msmd.nchan(rep_spw)
    msmd.done()

    # Get the center channel    
    center_chan_repspw = int(nchan_repspw/2)
    second_chan = int(1)
    penult_chan = int(nchan_repspw-2)
    
    # Need a check to confirm that it's not fully flagged in any of the measurement sets; and if so, have a fallback plan
    # I do not have this implemented currently

    # Construct the data selection string using this information
    spw_str_repbw = str(rep_spw) + ":" + str(center_chan_repspw)

    # When we add aggcont, we will need additional selection string heuristics added


    ###########################################################################################################################
    # Step 2: Determine imaging parameters
    ###########################################################################################################################

    # Currently already defined above via the input context, but I list here the pseudocode for how we might inplement in PL

    # The cell size, which is needed in X and Y for the imager, but we always use symmetric. This is also currently
    # estimated by im.advise, but I think we should implement our own calculation with contextual metadata.
    # cell = context['cell']
    # cell_x = cell
    # cell_y = cell
    #
    # Example pseudocode for calculating ourselves:
    # Get the beam size that the PI requested
    # des_beam = pl_context['PI_beam_size'] # not sure what the actual variable is, but it's definitely known
    # ppb = 5 # hardcoded; needs fallback for mitigation
    # cell_exact = des_beam / ppb   # this is good enough for the estimates we're doing in imageprecheck
    # cell = round(cell_exact, -int(math.floor(math.log10(abs(cell_exact)))) + 1)  # convert to 2 sig figs to be more reasonable


    # The image size in X and Y. Currently I believe this is estimated using im.advise(). I would suggest that we move toward an
    # explicit calculation ourselves from existing contextual metadata, as this should be straightforward.
    # npix_x = context['npix_x']
    # npix_y = context['npix_y']
    #
    # Example pseudocode for calculating ourselves:
    # Calculate the FoV from primary beam size at a given frequency:
    # if antenna = "12m":
    #     fov = 19 / 300. * ref_freq  # fov in arcsec, scaling by ref_freq in GHz 
    # elif antenna = "7m":
    #     fov = 33 / 300. * ref_freq  # fov in arcsec, scaling by ref_freq in GHz
    # fov_x = fov
    # fov_y = fov
    # I assume something more complicated has to be done to deal with mosaics, but moving on for now...
    #
    # Calulate imsize from FoV (round to the nearest even number factorizable by 2,3,5 to take advantage of FFT optimization)
    # npix_x = su.getOptimumSize(int(fov_x / cell_x))  # use CASA's internal routine to calculate this
    # npix_y = su.getOptimumSize(int(fov_x / cell_x))  # use CASA's internal routine to calculate this
    #
    # I think we also need to move to a bare minimum of 128 pixels for FFT stability for 7m images:
    # if npix_x < 128: npix_x = 128
    # if npix_y < 128: npix_y = 128



    ###########################################################################################################################
    # Step 3: Assign temp psf file name; probably needs a cleaner check for whether there's any conflict with existing files
    ###########################################################################################################################

    temp_psf_file = 'temp' + str(os.getpid()) + '.psf'



    ###########################################################################################################################
    # REP_BW PORTION OF THE CODE - Steps 4-7(a)
    ###########################################################################################################################

    ###########################################################################################################################
    # Step 4a: Iterate over all measurement sets (EB's) in the vis list, and retrieve the gridded weights for each MS.
    # This is how tclean works internally due to the refactor of moswt (see https://open-jira.nrao.edu/browse/CAS-12395). Each 
    # MS in the list of measurement sets is *individually* weighted to produce a weight density grid, and then the aggregate 
    # weight density grid (total_weights in this prototype) is used to create the PSF. 
    # In this step we also grab the naturally weighted sensitivity of each execution MS
    ###########################################################################################################################

    # Set up the lists we'll hold the weights and sensitivities in
    gwgts_list = []
    nat_sens_list = []


    # Iterate over MS's; this should probably be a while loop instead...
    for i, ms in enumerate(vis):
        # Check if this is the last measurement set; if so, keep the imager open so we can make a temp psf
        if i == len(vis)-1:
            # Get the weights and natural sensitivity and put in lists
            gwgts_tmp, nat_sens_tmp = retrieve_weights_and_sens(ms, moswt, spw_str_repbw, npix_x, npix_y, cell_x, cell_y, psf_file=temp_psf_file, inOneGo=inOneGo)
            # if there are multiple obsIDs in the MS, retrieve_weights_and_sens will return 
            # a list of weights and sensitivities, one for each obsID
            if isinstance(gwgts_tmp, list):
                for j in range(len(gwgts_tmp)):
                    gwgts_list.append(gwgts_tmp[j])
                    nat_sens_list.append(nat_sens_tmp[j])
            else:
                gwgts_list.append(gwgts_tmp)
                nat_sens_list.append(nat_sens_tmp)

        # If not, don't keep the imager open so that the data doesn't accidentally accumulate with multiple selection calls
        else:
            # Get the weights and natural sensitivity and put in lists
            gwgts_tmp, nat_sens_tmp = retrieve_weights_and_sens(ms, moswt, spw_str_repbw, npix_x, npix_y, cell_x, cell_y, psf_file=None, inOneGo=inOneGo)
            if isinstance(gwgts_tmp, list):
                for j in range(len(gwgts_tmp)):
                    gwgts_list.append(gwgts_tmp[j])
                    nat_sens_list.append(nat_sens_tmp[j])
            else:
                gwgts_list.append(gwgts_tmp)
                nat_sens_list.append(nat_sens_tmp)
                


    ###########################################################################################################################
    # Step 5a: Make the briggsbwtaper correction factor grid; see memo pdf attached to ticket
    ###########################################################################################################################

    corr_factor_grid = create_briggsbw_grid(npix_x, npix_y, frac_bw)



    ###########################################################################################################################
    # Step 6a: Loop over robust values and do the weighting/sensitivity calculation -> PSF
    # For each value, briggs weight the individual MS weights and aggregate into the total weights
    # For each MS, additionally calculate a sensitivity ratio of the briggs robust weighting : natural weighting
    # Use the total weights to calculate the psf and fit - this is the repBW PSF result
    ###########################################################################################################################

    # Make lists to hold the psf and sensitivity factor list for each robust value
    robust_psf_list_repbw = []
    robust_sens_factor_list = []  # this will be a list of lists

    # Loop over robust values
    for robust in robusts:
        # Hold the imaging weights post Briggs weighting and the sensitivity factors in these lists
        total_weights_list = []
        sens_factor_list = []

        # Loop over our gridded weights for each EB - gwgts_list is a list of numpy arrays, one for each EB, with the NATURAL weights
        for gwgts_init in gwgts_list:
            gwgts_init_sq = gwgts_init**2
            # Do the robust weighting and save the weights and sensitivity ratio factor (briggs : natural)
            adjusted_weights, sens_factor = weight(gwgts_init, gwgts_init_sq, robust, corr_factor_grid)
            total_weights_list.append(adjusted_weights)
            sens_factor_list.append(sens_factor)

        # Append sensitivities to the master list
        robust_sens_factor_list.append(sens_factor_list)

        # Turn it all back into a final weight grid
        total_weights = np.sum(np.array(total_weights_list), axis=0)   

        # Make the PSF and fit it
        psf_array = make_psf_from_weights(total_weights)
        psf_params = fit_psf(psf_array, temp_psf_file)
        robust_psf_list_repbw.append(psf_params)

    # cleanup the temp file
    shutil.rmtree(temp_psf_file)



    ###########################################################################################################################
    # Step 7a: Calculate the sensitivity associated with each robust value
    ###########################################################################################################################

    # Make a list to hold the sensitivity for each robust value
    robust_sensitivity_list_repbw = []

    # Loop over robust values
    for i, robust in enumerate(robusts):
        # Turn sensitivity lists into arrays for math
        sens_factor_arr = np.array(robust_sens_factor_list[i])
        nat_sens_arr = np.array(nat_sens_list)

        # Calculate the sensitivities for each EB at the given Briggs robust value
        briggs_sens_arr = sens_factor_arr * nat_sens_arr

        # Combine the sensitivities from each EB assuming it's all Gaussian noise:
        briggs_sens = 1/np.sqrt(np.sum((1/briggs_sens_arr)**2))

        # Adjust for mosaic sampling (very simple yes/no for Nyquist sampled mosaics currently; should eventually consider N_pt
        if n_pointings > 1:
            briggs_sens /= 1.59 # Eq. 9  ALMA memo 598

        # Adjust for bandwidth scaling
        briggs_sens /= np.sqrt((BufS / eff_chan_width))

        # Convert to mJy/bm
        briggs_sens *= 1000

        # Append to list
        robust_sensitivity_list_repbw.append(briggs_sens)



    ###########################################################################################################################
    # AggCont PORTION OF THE CODE - Steps 4-7(b); not yet added
    ###########################################################################################################################


    ###########################################################################################################################
    # Step 8: Report everything and print out
    ###########################################################################################################################

    # repBW reporting
    for i, robust in enumerate(robusts):
        print("Robust: " + '{0:.1f}'.format(robust) + "     Beam: " + '{0:.2f}'.format(robust_psf_list_repbw[i][1]['value']) + ' x ' + '{0:.2f}'.format(robust_psf_list_repbw[i][2]['value']) + " arcsec @ " + '{0:.2f}'.format(robust_psf_list_repbw[i][3]['value']) + " deg     Sens: " + '{0:.2E}'.format(robust_sensitivity_list_repbw[i]) + " mJy/bm")

    # Still need aggCont reporting 



    ###########################################################################################################################
    # Step 9: Robust tradeoff curve plot
    ###########################################################################################################################

    # Grab appropriate values from the psf params list
    robust_major_axes = np.array([params[1]['value'] for params in robust_psf_list_repbw])
    robust_minor_axes = np.array([params[2]['value'] for params in robust_psf_list_repbw])    

    ###########################################################################################################################
    # Step 10: Cleanup
    ###########################################################################################################################

    # Make sure the imager gets closed, so that additional data doesn't accumulate with later selction calls
    im.close()

    return(robusts, robust_major_axes, robust_minor_axes, robust_sensitivity_list_repbw)



def tradeoff_plot(robusts, robust_major_axes, robust_minor_axes, robust_sensitivity_list_repbw, 
                  band=None, color=None, min_AR=None, max_AR=None, goal_sens=0,ls='-'):

    # Calculate geometric mean equivalent beamsize:
    robust_mean_beams = np.sqrt(robust_minor_axes*robust_major_axes)

    # Show where the PI goals were
    if min_AR:
        pl.axhline(min_AR, color='k', linestyle='--', linewidth=2.)
    if max_AR:
        pl.axhline(max_AR, color='k', linestyle='--', linewidth=2.)
    if min_AR and max_AR:
        pl.axhspan(min_AR, max_AR, color='gray', alpha=0.2)
    ax = pl.gca()
    if goal_sens > 0:
        pl.axvline(goal_sens, color='r', linestyle='--', linewidth=2.)
        pl.arrow(goal_sens, np.mean(robust_major_axes), -0.2*np.ptp(robust_sensitivity_list_repbw), 0, transform=ax.transData, color='r', width=0.02*np.ptp(robust_major_axes))

    if color:
        col= color
    else:
        col = 'gray'
    if band:
        pl.fill_between(robust_sensitivity_list_repbw, robust_minor_axes, robust_major_axes, color=col, alpha=0.2)
    else:
        major_plot, = pl.plot(robust_sensitivity_list_repbw, robust_major_axes, color='darkorange', linewidth=1.,linestyle=ls,alpha=0.3)
        pl.scatter(robust_sensitivity_list_repbw, robust_major_axes, color='darkorange',alpha=0.2)

        minor_plot, = pl.plot(robust_sensitivity_list_repbw, robust_minor_axes, color='firebrick', linewidth=1., linestyle=ls,alpha=0.3)
        pl.scatter(robust_sensitivity_list_repbw, robust_minor_axes, color='firebrick',alpha=0.2)

        col = 'darkslateblue'

    mean_plot, = pl.plot(robust_sensitivity_list_repbw, robust_mean_beams, color=col, linewidth=2., linestyle=ls)
    pl.scatter(robust_sensitivity_list_repbw, robust_mean_beams, color=col)
    for rr in [-1., 0., 1., 2.]:
        if rr in robusts:
            i=np.argmin(np.abs(robusts-rr))
            pl.text(robust_sensitivity_list_repbw[i], robust_mean_beams[i], str(rr), color=col, fontsize=12, fontweight='bold', horizontalalignment='center', verticalalignment='bottom')



    pl.ylabel("Beam size (arcsec)")
    return(mean_plot)



def resolution_plot(robusts, robust_major_axes, robust_minor_axes, robust_mean_beams, ls='-', band=False, color=None):

    robust_mean_beams = np.sqrt(robust_minor_axes*robust_major_axes)

    if color:
        col= color
    else:
        col = 'gray'
    if band:
        pl.fill_between(robusts, robust_minor_axes, robust_major_axes, color=col, alpha=0.2)
    else:
        major_plot, = pl.plot(robusts, robust_major_axes, color='darkorange', linewidth=1.,linestyle=ls,alpha=0.3)
        pl.scatter(robusts, robust_major_axes, color='darkorange',alpha=0.2)

        minor_plot, = pl.plot(robusts, robust_minor_axes, color='firebrick', linewidth=1., linestyle=ls,alpha=0.3)
        pl.scatter(robusts, robust_minor_axes, color='firebrick',alpha=0.2)

        col = 'darkslateblue'

    mean_plot, = pl.plot(robusts, robust_mean_beams, color=col, linewidth=2., linestyle=ls)
    pl.scatter(robusts, robust_mean_beams, color=col)

    pl.xlabel("Robust value")
    pl.ylabel("Beam size (arcsec)")

    return(mean_plot)




def make_plots(context1, galaxy, dobbw=True):
    # calculate beams, and make beam as a function of robust plot
    pl.clf()
    if dobbw:
        # briggsbwtaper, moswt=F
        robusts, bmaj_bwF, bmin_bwF, sens_bwF = imageprecheck(context1)
        bbwtaper_plot = resolution_plot(context1["robusts"], bmaj_bwF, bmin_bwF, sens_bwF, band=True, color='green')

        # briggsbwtaper, moswt=T
        context1['moswt'] = True
        robusts, bmaj_bwT, bmin_bwT, sens_bwT = imageprecheck(context1)
        mosT_plot = resolution_plot(context1["robusts"], bmaj_bwT, bmin_bwT, sens_bwT, ls=':', band=True, color='blue')

    # briggs, moswt=F
    context1['frac_bw'] = 0
    context1['moswt'] = False
    robusts, bmaj_bF, bmin_bF, sens_bF = imageprecheck(context1)
    briggs_plot = resolution_plot(context1["robusts"], bmaj_bF, bmin_bF, sens_bF, ls='--', band=True, color='red')

    # briggs, moswt=T
    context1['frac_bw'] = 0
    context1['moswt'] = True
    robusts, bmaj_bT, bmin_bT, sens_bT = imageprecheck(context1)
    briggs_mosT = resolution_plot(context1["robusts"], bmaj_bT, bmin_bT, sens_bT, ls='-.', band=True, color='gray')

    if dobbw:
        pl.legend([bbwtaper_plot, mosT_plot, briggs_plot, briggs_mosT],
                  ["briggsbwtaper, moswt=F", "briggsbwtaper, moswt=T", "briggs, moswt=F", "briggs, moswt=T"], fontsize=8)
    else:
        pl.legend([briggs_plot, briggs_mosT],
                  ["briggs, moswt=F", "briggs, moswt=T"], fontsize=8)

    # Comparison tables from tradeoff_phangspl:
    csvfiles = galaxy + "_test_imaging_summary" + np.array(["_brgs_mF.csv", "_brgs_mT.csv"])
    cols = ['r', 'k']
    for j, csvfile in enumerate(csvfiles):
        if os.path.exists(csvfile):
            t = Table.read(csvfile)
            pl.plot(t['robust'], t['bmaj_arcsec'], '*', color=cols[j])
            pl.plot(t['robust'], t['bmin_arcsec'], '*', color=cols[j])
        else:
            print("%s not found; skipping comparison table plotting" % (csvfile))

    pl.title("%s imsize=%d, cell=%s" % (galaxy, context1['npix_x'], context1['cell']))
    pl.savefig("%s_beamsize_vs_robust.png" % (galaxy), dpi=300)

    # now make beam/sensitivity tradeoff plot
    pl.clf()

    if dobbw:
        bbwtaper_plot = tradeoff_plot(context1["robusts"], bmaj_bwF, bmin_bwF, sens_bwF, band=True, color='green')
        bbwtaper_mosT = tradeoff_plot(context1["robusts"], bmaj_bwT, bmin_bwT, sens_bwT, band=True, color='blue')
    briggs_plot = tradeoff_plot(context1["robusts"], bmaj_bF, bmin_bF, sens_bF, band=True, color='red')
    briggs_mosT = tradeoff_plot(context1["robusts"], bmaj_bT, bmin_bT, sens_bT, band=True, color='gray')

    if dobbw:
        pl.legend([bbwtaper_plot, bbwtaper_mosT, briggs_plot, briggs_mosT],
                  ["briggsbwtaper, moswt=F", "briggsbwtaper, moswt=T", "briggs, moswt=F", "briggs, moswt=T"], fontsize=8)
    else:
        pl.legend([briggs_plot, briggs_mosT],
                  ["briggs, moswt=F", "briggs, moswt=T"], fontsize=8)

    # Comparison tables from tradeoff_phangspl:
    for j, csvfile in enumerate(csvfiles):
        if os.path.exists(csvfile):
            t = Table.read(csvfile)
            pl.plot(t['rms']*1000, t['bmaj_arcsec'], '*', color=cols[j])
            pl.plot(t['rms']*1000, t['bmin_arcsec'], '*', color=cols[j])

    pl.title("%s imsize=%d, cell=%s" % (galaxy, context1['npix_x'], context1['cell']))
    pl.xlabel("Sensitivity (mJy/bm)")
    pl.savefig("%s_beamsize_vs_sensitivity.png" % (galaxy), dpi=300)

    # now make beam/sensitivity tradeoff plot in K
    pl.clf()

    if dobbw:
        sens_bwF /= 8.185e-4 * 230.538**2 * bmaj_bwF * bmin_bwF
        sens_bwT /= 8.185e-4 * 230.538**2 * bmaj_bwT * bmin_bwT
    sens_bF /= 8.185e-4 * 230.538**2 * bmaj_bF * bmin_bF
    sens_bT /= 8.185e-4 * 230.538**2 * bmaj_bT * bmin_bT

    if dobbw:
        bbwtaper_plot = tradeoff_plot(context1["robusts"], bmaj_bwF, bmin_bwF, sens_bwF, band=True, color='green')
        bbwtaper_mosT = tradeoff_plot(context1["robusts"], bmaj_bwT, bmin_bwT, sens_bwT, band=True, color='blue')
    briggs_plot = tradeoff_plot(context1["robusts"], bmaj_bF, bmin_bF, sens_bF, band=True, color='red')
    briggs_mosT = tradeoff_plot(context1["robusts"], bmaj_bT, bmin_bT, sens_bT, band=True, color='gray')

    if dobbw:
        pl.legend([bbwtaper_plot, bbwtaper_mosT, briggs_plot, briggs_mosT],
                  ["briggsbwtaper, moswt=F", "briggsbwtaper, moswt=T", "briggs, moswt=F", "briggs, moswt=T"], fontsize=8)
    else:
        pl.legend([briggs_plot, briggs_mosT],
                  ["briggs, moswt=F", "briggs, moswt=T"], fontsize=8)

    # Comparison tables from tradeoff_phangspl:
    for j, csvfile in enumerate(csvfiles):
        if os.path.exists(csvfile):
            t = Table.read(csvfile)
            rms_k = t['rms'] * 1000 / (8.185e-4 * 230.538**2 * t['bmaj_arcsec'] * t['bmin_arcsec'])
            pl.plot(rms_k, t['bmaj_arcsec'], '*', color=cols[j])
            pl.plot(rms_k, t['bmin_arcsec'], '*', color=cols[j])

    pl.title("%s imsize=%d, cell=%s" % (galaxy, context1['npix_x'], context1['cell']))
    pl.xlabel("Sensitivity (K)")
    pl.savefig("%s_beamsize_vs_sensitivity_K.png" % (galaxy), dpi=300)
    



# ============================================================================================================================

context1 = {}

# not used in SSCALES plots, but could be re-added
context1['min_AR'] = 0.792 # arcsec
context1['max_AR'] = 1.188  # arcsec;  
context1['moswt'] = False
context1['n_pointings'] = 150  # only really matters that this is >1, for the Nyquist mosaic sensitivity correction; 
context1['spw_ids'] = [0]
context1['rep_spw'] = 0
# context1['frac_bw'] = 383./230430 # trimmed to vel range 
context1['frac_bw'] = 1./230 # 1 GHz spw
context1["robusts"] = np.linspace(-1.5,2,8) # 8
#context1['BufS'] = 3.843 # this is only used with eff_chan_width so both can be in km/s
#context1['eff_chan_width'] = 0.781
context1['goal_sens'] = 0.  # mJy/bm;  



ddir = "/lustre/cv/users/rindebet/galaxies/array_reduction/"

viss = [ddir+'/ngc0300_%d/ngc0300_%d_12m+7m_co21.ms/'%(i,i) for i in range(1,9)]
galaxies = ["ngc0300_%d"%i for i in range(1,9)]
context1['BufS'] = 3842. # 5 km/s
context1['eff_chan_width'] = 1953.


#viss = [ddir+'/ngc5236_%d/ngc5236_%d_12m+7m_co21.ms/'%(i,i) for i in range(1,12)]
#galaxies = ["ngc5236_%d"%i for i in range(1,12)]

#viss = [ddir+'/ngc0300_%d/ngc0300_%d_12m+7m_co21.ms/'%(i,i) for i in range(6,7)]
#galaxies = ["ngc0300_%d"%i for i in range(6,7)]

#viss = [ddir+'/ngc5236_4/ngc5236_4_2025.1.00576.L_12m_1_co21.ms/']
#galaxies = ["ngc5236_4"]


context1['npix_x'] = 1400
context1['npix_y'] = 1400
context1["cell"] = "0.15arcsec"

context1['frac_bw'] = 1./230 # 1 GHz spw
context1['moswt'] = False
context1['vis'] = [ddir+'/ngc0300_8/ngc0300_8_12m+7m_co21.ms/']
galaxy = 'ngc0300_8'

# phangs PL script runs on 1 channel of MS which is 2.7km/s
context1['BufS'] = 2.7
context1['eff_chan_width'] = 2.7

make_plots(context1, galaxy, dobbw=False)



# for i, vis in enumerate(viss):
#     context1['frac_bw'] = 1./230 # 1 GHz spw
#     context1['moswt'] = False
#     context1['vis'] = [vis]
#     galaxy = galaxies[i]
#     make_plots(context1, galaxy)


# context1['vis'] = ['/lustre/cv/users/rindebet/galaxies/array_reduction/ngc0300_3/ngc0300_3_2025.1.00576.L_12m_1_1_co21.ms/',
#                    '/lustre/cv/users/rindebet/galaxies/array_reduction/ngc0300_3/ngc0300_3_2025.1.00576.L_7m_1_co21.ms/',
#                    '/lustre/cv/users/rindebet/galaxies/array_reduction/ngc0300_3/ngc0300_3_2025.1.00576.L_7m_2_co21.ms/',
#                    '/lustre/cv/users/rindebet/galaxies/array_reduction/ngc0300_3/ngc0300_3_2025.1.00576.L_7m_3_co21.ms/',
#                    '/lustre/cv/users/rindebet/galaxies/array_reduction/ngc0300_3/ngc0300_3_2025.1.00576.L_7m_4_co21.ms/']
# fieldID = "137,32,32,32,32"
# galaxy = "ngc0300_3_12p7m"

# context1['vis'] = ['../ngc5236_8/ngc5236_8_2025.1.00576.L_12m_1_1_co21.ms']
# fieldID = 71
# context1['vis'] = ['../ngc5236_8/ngc5236_8_12m+7m_co21.ms/']
# fieldID = "129,29"
# galaxy = "ngc5236_8"
# 
# context1['vis'] = ['../ngc5236_5/ngc5236_5_12m+7m_co21.ms/']
# fieldID = "139,29"
# galaxy = "ngc5236_5"
# 
# context1['npix_x'] = 1200
# context1['npix_y'] = 1200
# context1["cell"] = "0.125arcsec"

# phangs test overrides the overrides.
# context1['npix_x'] = 4250
# context1['npix_y'] = 4250
# context1["cell"] = "0.072arcsec"



# context1['BufS'] = 2.7
# context1['eff_chan_width'] = 2.7

# context1['vis'] = ['/lustre/cv/users/rindebet/galaxies/array_reduction/ngc0253_1/ngc0253_1_2025.1.00576.L_12m_1_1_co21.ms/']
# galaxy = "ngc0253_1_TM1_EB1"
# 
# context1['vis'] = ['/lustre/cv/users/rindebet/galaxies/array_reduction/ngc0253_1/ngc0253_1_12m+7m_co21.ms/']
# galaxy = "ngc0253_1"
# 
# context1['npix_x'] = 1000
# context1['npix_y'] = 1000
# context1["cell"] = "0.25arcsec"
# make_plots(context1, galaxy, dobbw=False)


print("done")
