from astropy.io import fits
from astropy.stats import sigma_clip
from astropy import units as u
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import distance_transform_edt
import matplotlib.pyplot as pl
from glob import glob
pl.ion()


baseline = 'co21'
trimbase = [1,1] # FFS the images arent the same size

faintlines = ['C18O10','CS21']
faintlines = ['13co21','c18o21','h2co303']
cloud = 'ngc5236_8'
nbin=4
evenbinsize = False # put same # pixels in each bin, approximately
velshift = False
median_spectra = False
show_peak_intensity_map = True # show peak intensity instead of peak velocity
nsigma = 1.5 # cutoff below which we ignore values in the base line

if median_spectra:
    stack_function = np.nanmedian
    stack_name = "Median"
else:
    stack_function = np.nanmean
    stack_name = "Mean"

ddir = "/lustre/cv/users/rindebet/galaxies/array_reduction/derived/"+cloud
base_files = glob(f"{ddir}/{cloud}*_{baseline}.fits")

if len(base_files) == 0:
    raise FileNotFoundError(f"No base files found for {cloud} {baseline}")
elif len(base_files) > 1:
    raise FileExistsError(f"Multiple base files found for {cloud} {baseline}")

faint_hdus = []
for faintline in faintlines:
    faint_files = glob(f"{ddir}/{cloud}*{faintline}_regrid.fits")
    if len(faint_files) == 0:
        raise FileNotFoundError(f"No faint files found for {cloud} {faintline}")
    elif len(faint_files) > 1:
        raise FileExistsError(f"Multiple faint files found for {cloud} {faintline}")
    faint_hdus.append(fits.open(faint_files[0])[0])

base_hdu = fits.open(base_files[0])[0]
peak_base = np.nanmax(base_hdu.data,axis=0)


def imshift(hdu1,hdu2):
    # Shift hdu2 to the grid of hdu1, assuming they have the same WCS and pixel scale.
    assert np.isclose(float(hdu1.header['crval1']), float(hdu2.header['crval1']))
    assert np.isclose(float(hdu1.header['crval2']), float(hdu2.header['crval2']))
    assert np.isclose(float(hdu1.header['crval3']), float(hdu2.header['crval3']))
    assert np.isclose(float(hdu1.header['cdelt1']), float(hdu2.header['cdelt1']))
    assert np.isclose(float(hdu1.header['cdelt2']), float(hdu2.header['cdelt2']))
    assert np.isclose(float(hdu1.header['cdelt3']), float(hdu2.header['cdelt3']))

    crpix3_hdu1 = hdu1.header['crpix3']
    crpix1_hdu1 = hdu1.header['crpix1']
    crpix2_hdu1 = hdu1.header['crpix2']
    crpix3_hdu2 = hdu2.header['crpix3']
    crpix1_hdu2 = hdu2.header['crpix1']
    crpix2_hdu2 = hdu2.header['crpix2']

    offset_k = crpix3_hdu1 - crpix3_hdu2
    offset_i = crpix1_hdu1 - crpix1_hdu2
    offset_j = crpix2_hdu1 - crpix2_hdu2

    # CRPIX coordinates refer to a one-pixel-centered grid; the pixel
    # displacement must therefore be integral for corresponding pixels.
    if not np.isclose(offset_k, round(offset_k)):
        raise ValueError("CRPIX3 difference is not an integer pixel offset")
    if not np.isclose(offset_i, round(offset_i)):
        raise ValueError("CRPIX1 difference is not an integer pixel offset")
    if not np.isclose(offset_j, round(offset_j)):
        raise ValueError("CRPIX2 difference is not an integer pixel offset")

    offset_k = int(round(offset_k))
    offset_i = int(round(offset_i))
    offset_j = int(round(offset_j))
    print(f"Shifting hdu2 to hdu1 grid: offset_k={offset_k}, offset_j={offset_j}, offset_i={offset_i}")

    s1 = hdu1.data.shape
    s2 = hdu2.data.shape
    if len(s1) < 3 or len(s2) < 3:
        raise ValueError("hdu1 and hdu2 data must have spectral and two spatial dimensions")

    new2 = np.zeros(s1, dtype=hdu2.data.dtype)

    def overlap_slices(src_len, dst_len, offset):
        # src[index] maps to dst[index + offset]
        src_start = max(0, -offset)
        src_stop = min(src_len, dst_len - offset)
        if src_stop <= src_start:
            return None, None
        dst_start = src_start + offset
        dst_stop = src_stop + offset
        return slice(src_start, src_stop), slice(dst_start, dst_stop)

    src_k, dst_k = overlap_slices(s2[0], s1[0], offset_k)
    src_i, dst_i = overlap_slices(s2[1], s1[1], offset_i)
    src_j, dst_j = overlap_slices(s2[2], s1[2], offset_j)

    if src_k is None or src_i is None or src_j is None:
        return new2

    # hdu2[k, i, j] corresponds to hdu1[k + offset_k, i + offset_i, j + offset_j]
    new2[dst_k, dst_i, dst_j] = hdu2.data[src_k, src_i, src_j]

    return new2


def velocity_axis(cube_hdu):
    channel = np.arange(cube_hdu.data.shape[0])
    axis_values = (
        cube_hdu.header["CRVAL3"]
        + (channel + 1 - cube_hdu.header["CRPIX3"]) * cube_hdu.header["CDELT3"]
    )

    ctype3 = cube_hdu.header.get("CTYPE3", "").strip().upper()
    if ctype3 in {"VEL", "VELRAD", "VRAD", "VOPT", "VELO"}:
        # The FITS axis already contains velocities; preserve those values,
        # converting only their declared unit to match this function's km/s output.
        cunit3 = cube_hdu.header.get("CUNIT3", "km/s")
        return (axis_values * u.Unit(cunit3)).to_value(u.km / u.s)

    frequency = axis_values
    restfreq = cube_hdu.header["RESTFRQ"]
    return (restfreq - frequency) / restfreq * 299792.458


def hanning_smooth(spectrum):
    # classic radio-astronomy 3-tap Hanning smooth: weights 0.25, 0.5, 0.25
    window = np.hanning(5)[1:-1]
    window = window / window.sum()
    padded = np.pad(spectrum, 1, mode="edge")
    return np.convolve(padded, window, mode="valid")


def hanning_smooth_wide(spectrum):
    # wider 5-tap Hanning smooth for heavier smoothing
    window = np.hanning(7)[1:-1]
    window = window / window.sum()
    padded = np.pad(spectrum, 2, mode="edge")
    return np.convolve(padded, window, mode="valid")

# Keep pixels more than biffpix pixels from NaNs, including the image boundary.
# This mask is used for thresholding, binning, and stacking.
biffpix = 10
distance_from_invalid = distance_transform_edt(
    np.pad(np.isfinite(peak_base), 1, mode="constant", constant_values=False)
)[1:-1, 1:-1]
valid_peak_area = distance_from_invalid > biffpix

finite_peak_values = peak_base[valid_peak_area]
clipped_peak_values = sigma_clip(finite_peak_values, sigma=3, maxiters=3).compressed()
if len(clipped_peak_values) == 0:
    raise ValueError("peak_base has no finite unmasked pixels for RMS calculation")
peak_rms = np.sqrt(np.mean(clipped_peak_values**2))
peak_threshold = nsigma * peak_rms
print(f"peak_threshold={peak_threshold}")

finite_peak = valid_peak_area & (peak_base >= peak_threshold)
peak_values = np.sort(peak_base[finite_peak])
npix = len(peak_values)

if npix == 0:
    raise ValueError("peak_base has no finite pixels above the clipped RMS threshold to bin")
if nbin < 1:
    raise ValueError("nbin must be at least 1")
if evenbinsize and npix < nbin:
    raise ValueError("nbin cannot exceed the number of finite peak_base pixels")

peak_bin = np.full(peak_base.shape, -1, dtype=int)
if evenbinsize:
    bin_size = npix // nbin
    extra_faint_pixels = npix % nbin
    bin_ends = extra_faint_pixels + bin_size * np.arange(1, nbin + 1)
    intensity_bins = np.concatenate(([peak_values[0]], peak_values[bin_ends - 1]))

    ranked_bin = np.empty(npix, dtype=int)
    sorted_index = np.argsort(peak_base[finite_peak])
    bin_starts = np.concatenate(([0], bin_ends[:-1]))
    for ibin, (start, end) in enumerate(zip(bin_starts, bin_ends)):
        ranked_bin[sorted_index[start:end]] = ibin
    peak_bin[finite_peak] = ranked_bin
else:
    intensity_bins = np.linspace(peak_threshold, np.max(finite_peak_values), nbin + 1)
    peak_bin[finite_peak] = np.searchsorted(
        intensity_bins[1:-1],
        peak_base[finite_peak],
        side="right",
    )

bin_counts = np.bincount(peak_bin[finite_peak], minlength=nbin)
valid_bins = np.where(bin_counts > 0)[0]
if len(valid_bins) == 0:
    raise ValueError("No populated intensity bins to plot")

mean_peak_intensity = np.full(nbin, np.nan)

for ibin in valid_bins:
    bin_mask = peak_bin == ibin
    mean_peak_intensity[ibin] = np.nanmean(peak_base[bin_mask])

line_colors = pl.cm.jet(np.linspace(0, 1, nbin))
base_velocity = velocity_axis(base_hdu)
base_peak_velocity = np.full(peak_base.shape, np.nan)
base_peak_velocity[finite_peak] = base_velocity[
    np.nanargmax(base_hdu.data[:, finite_peak], axis=0)
]

pl.rcParams["axes.labelsize"] = 8
pl.rcParams["xtick.labelsize"] = 7
pl.rcParams["ytick.labelsize"] = 7

nrows = 2 + len(faintlines) // 2
fig, axes = pl.subplots(
    nrows, 2, sharex=False, figsize=(8, 3 * nrows), constrained_layout=True
)
spectra_axes = {baseline: axes[0, 0], faintlines[0]: axes[1, 0]}
for index, faintline in enumerate(faintlines[1:]):
    spectra_axes[faintline] = axes[2 + index // 2, index % 2]
if len(faintlines) % 2 == 0:
    axes[-1, -1].set_visible(False)
lines_info = [(baseline, base_hdu)] + list(zip(faintlines, faint_hdus))
stacked_peak_intensity = {line: np.full(nbin, np.nan) for line, _ in lines_info}

for panel_index, (line, cube_hdu) in enumerate(lines_info):
    #if line != baseline:
    #    cube_hdudata = imshift(base_hdu, cube_hdu)
    #else:
    cube_hdudata = cube_hdu.data

    velocity = velocity_axis(cube_hdu)
    if velshift:
        velocity_plot = velocity - np.nanmedian(base_peak_velocity[finite_peak])
    else:
        velocity_plot = velocity

    stacked_spectra = np.full((nbin, cube_hdudata.shape[0]), np.nan)
    for ibin in valid_bins:
        bin_mask = peak_bin == ibin
        if velshift:
            shifted_spectra = np.full((cube_hdudata.shape[0], np.sum(bin_mask)), np.nan)
            for pixel_index, (spectrum, peak_velocity) in enumerate(zip(
                cube_hdudata[:, bin_mask].T,
                base_peak_velocity[bin_mask],
            )):
                finite_spectrum = np.isfinite(spectrum)
                if np.sum(finite_spectrum) < 2:
                    continue
                shifted_velocity = velocity - peak_velocity
                velocity_order = np.argsort(shifted_velocity[finite_spectrum])
                shifted_spectra[:, pixel_index] = np.interp(
                    velocity_plot,
                    shifted_velocity[finite_spectrum][velocity_order],
                    spectrum[finite_spectrum][velocity_order],
                    left=np.nan,
                    right=np.nan,
                )
            stacked_spectra[ibin] = stack_function(shifted_spectra, axis=1)
        else:
            stacked_spectra[ibin] = stack_function(cube_hdudata[:, bin_mask], axis=1)

    axis = spectra_axes.get(line)
    for ibin in valid_bins[::-1]:
        if np.nanmax(stacked_spectra[ibin]) < 1:
            stacked_spectra[ibin] = hanning_smooth_wide(stacked_spectra[ibin])
        stacked_peak_intensity[line][ibin] = np.nanmax(stacked_spectra[ibin])
        if axis is not None:
            axis.plot(
                velocity_plot,
                stacked_spectra[ibin],
                color=line_colors[ibin],
                label=f"{mean_peak_intensity[ibin]:.2f} K",
            )
    if axis is not None:
        axis.set_ylabel(f"{stack_name} {line} (K)")
        if panel_index == 0:
            if velshift:
                axis.set_title(f"{cloud} shifted and stacked spectra")
            else:
                axis.set_title(f"{cloud} stacked spectra")
            axis.legend(title="Mean peak",prop={"size": 8})
bottom_xlabel = "Velocity offset (km/s)" if velshift else "Velocity (km/s)"
for axis in spectra_axes.values():
    axis.set_xlabel(bottom_xlabel)
#pl.yscale("log")
#pl.ylim(peak_rms/5, None)

for faintline in faintlines:
    axes[1, 1].plot(
        stacked_peak_intensity[baseline][valid_bins],
        stacked_peak_intensity[faintline][valid_bins],
        "o-",
        label=faintline,
    )
axes[1, 1].set_xlabel(f"{stack_name} {baseline} peak (K)")
axes[1, 1].set_ylabel(f"{stack_name} faint line peak (K)")
axes[1, 1].axhline(0, color="black", linewidth=1)
axes[1, 1].legend(fontsize=8)


celestial_wcs = WCS(base_hdu.header).celestial
axes[0, 1].remove()
map_axis = fig.add_subplot(axes[0, 1].get_subplotspec(), projection=celestial_wcs)
if show_peak_intensity_map:
    map_data = np.where(peak_base >= peak_threshold, peak_base, np.nan)
    map_label = "Peak intensity (K)"
else:
    map_data = base_peak_velocity
    map_label = "Peak velocity (km/s)"
map_cmap = pl.get_cmap("jet").copy()
map_cmap.set_bad("white")
map_image = map_axis.imshow(map_data, origin="lower", cmap=map_cmap)
upper_half_peak_mask = finite_peak & (peak_bin >= nbin // 2) & np.isfinite(map_data)
gray_mask = np.ma.masked_where(
    ~upper_half_peak_mask,
    np.full(peak_base.shape, 0.5),
)
# map_axis.imshow(
#     gray_mask,
#     origin="lower",
#     cmap="gray",
#     vmin=0,
#     vmax=1,
#     alpha=0.5,
#     interpolation="nearest",
# )
map_axis.set_xlabel("RA")
map_axis.set_ylabel("Dec")
pl.colorbar(map_image, ax=map_axis, label=map_label)



filename = f"{cloud}_{stack_name.lower()}_spectra"
if median_spectra:
    filename+= "_median"
else:
    filename+= "_mean"
if evenbinsize:
    filename += "_evenpixperbin"
if velshift:
    pl.savefig(f"{filename}_velshift.png")
else:
    pl.savefig(f"{filename}.png")

print("Peak intensities for each bin:")
for ibin in valid_bins:
    print(f"Bin {ibin}: {mean_peak_intensity[ibin]:.2f} K")


print("Finished saving spectra plots.")
