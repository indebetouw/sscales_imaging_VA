import sys
import os
import logging

sdir = '/lustre/cv/users/rindebet/local/github/sscales_imaging_VA/'
key_file = sdir+'master_key_sscales_briggs.txt'
sys.path.append(os.path.expanduser(sdir))
sys.path.append(os.path.expanduser("/home/casa/contrib/bitbucket/AIV/analysis_scripts/"))
sys.path.append(os.path.expanduser("/lustre/cv/users/rindebet/local/github/phangs_imaging_scripts/phangsPipeline"))

from phangsPipeline import handlerKeys as kh
from phangsPipeline import handlerTestImaging as tih
from phangsPipeline import phangsLogger as pl
from phangsPipeline import utilsFilenames as fnames
pl.setup_logger(level='DEBUG', logfile=None)

# Suppress Matplotlib/font-manager discovery messages without changing PHANGS logging.
logging.getLogger('matplotlib').setLevel(logging.WARNING)
logging.getLogger('matplotlib.font_manager').setLevel(logging.WARNING)

# initialize handlers
this_kh = kh.KeyHandler(master_key=key_file)

this_tih = tih.TestImagingHandler(key_handler=this_kh)

gal="ngc0253_1"
gal="ngc0300_8"
config = "12m+7m"
#config= "12m"

#this_tih.set_targets(only=['ngc0253_1','ngc0253_2','ngc0253_3','ngc0253_4','ngc0253_6','ngc0253_5','ngc0253_7','ngc0253_8','ngc0253_9','ngc0253_10','ngc0253_11','ngc0253_12','ngc0253_13'])
this_tih.set_targets(only=[gal]) #,'ngc7793_2','ngc7793_3','ngc7793_4','ngc7793_5'])

#this_tih.set_targets(only=['ngc0253_6'])
this_tih.set_interf_configs(only=[config]) #,'7m','12m+7m'])
this_tih.set_line_products(only=['co21'])
this_tih.set_no_cont_products(no_cont=True)

# Define test parameters
this_tih.set_test_params(
    weightings=[
        'briggs', 'briggs', 'briggs', 'briggs',
        'briggs', 'briggs', 'briggs'],
    robustnums=[
        -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0],
    tapers_arcsec=[
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
)

print("TARGETS BEFORE LOOP:", this_tih.get_targets())
# Print the actual staged MS filenames selected for this target/config.
imaging_dir = this_kh.get_imaging_dir_for_target(gal, changeto=False)
print("ACTUAL INPUT MS FILES FOR", gal, config)
for this_target, this_project, this_array_tag, this_obsnum in \
        this_kh.loop_over_input_ms(target=[gal], config=[config], project=None):
    staged_ms = fnames.get_staged_msname(
        target=this_target,
        project=this_project,
        array_tag=this_array_tag,
        obsnum=this_obsnum,
        product='co21',
    )
    staged_ms_path = os.path.join(imaging_dir, staged_ms)
    contsub_path = staged_ms_path + '.contsub'
    print(
        f"  array={this_array_tag}, obsnum={this_obsnum}: "
        f"{staged_ms_path} | contsub={os.path.isdir(contsub_path)} | "
        f"raw={os.path.isdir(staged_ms_path)}"
    )

# Run the test imaging loop
# To remake any images, set overwrite=True
results = this_tih.loop_test_imaging(overwrite=False,channel=140)

# Generate all diagnostic plots and export CSV in one call
# Exports an HTML report showing the results table and diagnostic plots
# together.
this_tih.make_report()

# Print summary
this_tih.print_summary()

# Create summary CSV
this_tih.export_summary_csv()

# Suggested weighting:
suggestion = this_tih.suggest_optimal(target_resolution_arcsec=0.6)
