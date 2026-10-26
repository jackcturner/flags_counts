from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

# Random seed for reproducibility.
random_seed = 42

# Use this style file.
style_file = Path(__file__).parent.parent / "flags.mplstyle"
plt.style.use(style_file)

# Some useful paths.
data_dir = Path(__file__).parent.parent / "data"
plots_dir = Path(__file__).parent.parent / "plots"

info_path = f'{data_dir}/flags_internal_info.hdf5'
counts_path = f'{data_dir}/flags_galaxy_counts_v0306.hdf5'
variations_path = f'{data_dir}/flags_galaxy_counts_nopano_v0506.hdf5'
model_path = f'{data_dir}/model_counts_v0706.hdf5'
cv_grid_path = f'{data_dir}/cv_grid.npy'

# Whether to save plots.
save = False

# The magnitude bins to use for the counts.
bins = np.arange(start=9.75, stop=32.25, step=0.5)

# The filters, surveys and models to use for the main analysis.
flags_bands = ['JWST/NIRCam.F090W', 'JWST/NIRCam.F115W', 'JWST/NIRCam.F150W', 'JWST/NIRCam.F200W', 
               'JWST/NIRCam.F277W', 'JWST/NIRCam.F356W', 'JWST/NIRCam.F410M', 'JWST/NIRCam.F444W']

surveys = ['ceers', 'cosmos_web', 'gds', 'gdn', 'origins', 'ngdeep', 'cosmos', 'uds', 'sapphires']
panoramic_fields = ['j000352m1120', 'j010408m5508', 'j013444m1532', 'j013900m1019', 'j014428p1715',
                    'j031404m1759', 'j090000p0207', 'j093452p6116', 'j094232p0923', 'j100736p2109',
                    'j121932p0330', 'j123140m1618', 'j093144p0819', 'j130016p1215', 'j131432p2432', 
                    'j134348p5549', 'j142536p5630', 'j144904m1017', 'j145652p2444', 'j150604p5409',
                    'j170720p5853', 'j224604m0518', 'j224616m0531', 'j234512m4235']

sims = ['DREaM', 'EAGLE', 'GALFORM', 'GALFORM_EFB', 'JAGUAR', 'SAGE', 'SCSAM', 'SPRITZ_1', 'SPRITZ_4']

