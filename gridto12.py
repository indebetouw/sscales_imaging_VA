from glob import glob
import os
from astropy import units as u
from spectral_cube import SpectralCube

mainline='co21'
faintlines=['13co21','c18o21','h2co303']

cloud = 'ngc5236_8'
ddir = "/lustre/cv/users/rindebet/galaxies/array_reduction/derived/"+cloud
base_files = glob(f"{ddir}/{cloud}*_{mainline}.fits")

if len(base_files) == 0:
    raise FileNotFoundError(f"No base files found for {cloud} {mainline}")
elif len(base_files) > 1:
    raise FileExistsError(f"Multiple base files found for {cloud} {mainline}")

base_file = base_files[0]
base_cube = SpectralCube.read(base_file)
base_cube.allow_huge_operations = True
print()
print(f"Base cube: {base_file}, shape: {base_cube.shape}")


def spectralcube_regrid_3d(input_file, template_cube, output_file):
    # Match the SpectralCube tutorial workflow: convert both cubes to velocity,
    # resample spectrally, then reproject spatially with a full 3D target header.
    in_cube = SpectralCube.read(input_file)
    in_cube.allow_huge_operations = True

    restfreq = template_cube.header.get('RESTFRQ', None)
    if restfreq is None:
        raise ValueError(
            "Template cube is missing RESTFRQ; cannot enforce velocity-space regridding."
        )
    rest_value = restfreq * u.Hz

    target_cube_vel = template_cube.with_spectral_unit(
        u.km / u.s,
        velocity_convention='radio',
        rest_value=rest_value,
    )
    target_cube_vel.allow_huge_operations = True

    in_cube_vel = in_cube.with_spectral_unit(
        u.km / u.s,
        velocity_convention='radio',
        rest_value=rest_value,
    )
    in_cube_vel.allow_huge_operations = True

    target_axis = target_cube_vel.spectral_axis
    spectrally_regridded = in_cube_vel.spectral_interpolate(
        target_axis,
        suppress_smooth_warning=True,
    )
    spectrally_regridded.allow_huge_operations = True

    # reproject() expects a valid cube/header WCS, not a 2D celestial-only header.
    # Use the complete velocity-converted template header and set its dimensions.
    target_header = target_cube_vel.header.copy()
    target_header['NAXIS'] = 3
    target_header['NAXIS1'] = target_cube_vel.shape[2]
    target_header['NAXIS2'] = target_cube_vel.shape[1]
    target_header['NAXIS3'] = target_cube_vel.shape[0]

    out_cube = spectrally_regridded.reproject(target_header)
    out_cube.allow_huge_operations = True
    out_cube.write(output_file, overwrite=True)

for fl in faintlines:
    print(fl)
    faint_files = glob(f"{ddir}/{cloud}*{fl}.fits")
    if len(faint_files) == 0:
        raise FileNotFoundError(f"No faint files found for {cloud} {fl}")
    elif len(faint_files) > 1:
        raise FileExistsError(f"Multiple faint files found for {cloud} {fl}")

    faint_file = faint_files[0]
    out_file = f"{ddir}/{cloud}_{fl}_regrid.fits"
    if os.path.exists(out_file):
        print(f"Output file {out_file} already exists. Skipping regridding.")
        continue    
    print(f"Regridding {faint_file} to match {base_file}, output: {out_file}")
    spectralcube_regrid_3d(faint_file, base_cube, out_file)
