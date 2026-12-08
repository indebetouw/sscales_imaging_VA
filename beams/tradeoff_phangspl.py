import sys
import os

sdir = '/lustre/cv/users/rindebet/local/github/sscales_imaging_VA/'
key_file = sdir+'master_key_sscales_briggs.txt'
sys.path.append(os.path.expanduser(sdir))
sys.path.append(os.path.expanduser("/home/casa/contrib/bitbucket/AIV/analysis_scripts/"))
sys.path.append(os.path.expanduser("/lustre/cv/users/rindebet/local/github/phangs_imaging_scripts/phangsPipeline"))

from phangsPipeline import handlerKeys as kh
from phangsPipeline import handlerTestImaging as tih
from phangsPipeline import phangsLogger as pl
pl.setup_logger(level='DEBUG', logfile=None)

# initialize handlers
this_kh = kh.KeyHandler(master_key=key_file)

this_tih = tih.TestImagingHandler(key_handler=this_kh)

gal="ngc0253_1"

print("list(this_kh.loop_over_input_ms(target=['"+gal+"'], config=['12m+7m'], project=None))", 
      list(this_kh.loop_over_input_ms(target=[gal], config=['12m+7m'], project=None)))


#this_tih.set_targets(only=['ngc0253_1','ngc0253_2','ngc0253_3','ngc0253_4','ngc0253_6','ngc0253_5','ngc0253_7','ngc0253_8','ngc0253_9','ngc0253_10','ngc0253_11','ngc0253_12','ngc0253_13'])
this_tih.set_targets(only=[gal]) #,'ngc7793_2','ngc7793_3','ngc7793_4','ngc7793_5'])

#this_tih.set_targets(only=['ngc0253_6'])
this_tih.set_interf_configs(only=['12m+7m'])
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
# Run the test imaging loop
# To remake any images, set overwrite=True
results = this_tih.loop_test_imaging(overwrite=False)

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
