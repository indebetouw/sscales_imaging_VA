import os
# can't use this in casalith!
#from casatasks import imregrid, exportfits

from glob import glob

mainline='co21'
faintlines=['13co21','c18o21','h2co303']

cloud = 'ngc5236_8'
ddir = "/lustre/cv/users/rindebet/galaxies/array_reduction/derived/"+cloud
base_files = glob(f"{ddir}/{cloud}*_{mainline}.image")

if len(base_files) > 1:
    raise FileExistsError(f"Multiple base files found for {cloud} {mainline}")
elif len(base_files) == 0:
    base_files = glob(f"{ddir}/{cloud}*_{mainline}.fits")
    if len(base_files) == 0:
        raise FileNotFoundError(f"No base files found for {cloud} {mainline}")
    elif len(base_files) > 1:
        raise FileExistsError(f"Multiple base files found for {cloud} {mainline}")
    else:
        importfits(base_files[0], f"{ddir}/{cloud}_{mainline}.image", overwrite=True)
        base_files=[f"{ddir}/{cloud}_{mainline}.image"]

base_file = base_files[0]

for line in faintlines:
    line_files = glob(f"{ddir}/{cloud}*_{line}.fits")
    if len(line_files) == 0:
        raise FileNotFoundError(f"No files found for {cloud} {line}")
    elif len(line_files) > 1:
        raise FileExistsError(f"Multiple files found for {cloud} {line}")

    line_file = line_files[0]
    output_file = f"{ddir}/{cloud}_{line}_regrid.image"

    print()
    if not os.path.exists(output_file):
        print(f"Regridding {line_file} to match {base_file}, saving to {output_file}")
        imregrid(line_file, base_file, output_file)
        exportfits(output_file, f"{ddir}/{cloud}_{line}_regrid.fits", overwrite=True)
    
