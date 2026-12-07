# First Light and Assembly of GalaxieS (FLAGS) I: The JWST/NIRCam Number Counts and IGL as Constraints on Galaxy Formation Models

Analysis code used to perform the analysis and construct the plots presented in the FLAGS-I. If you use any of this functionality, please cite the paper at [arXiv:2608.07668](https://arxiv.org/abs/2608.07668). 

## Overview  

The code is seperated into three main components.

`processing` - Example scripts for background subtracting, masking and constructing galaxy catalogues from JWST/NIRCam imaging.

`analysis` - Scripts for measuring the galaxy number counts and IGL from the NIRCam, simulated and semi-empirical catalogues.

`plotting` - Construct each of the plots presented in the paper. These will look a lot nicer if you have `LaTeX` on your `PATH`. PDF and PNG versions of each are pre-generated in the `plots` folder.

Most options that you are likely to need to change, such as directory names and paths, are controlled by `config.py`.

## Installation

Start by cloning the repository to a convinient location,

```
git clone https://github.com/jackcturner/flagsI.git
```

It is recommended that you work in a virtual enviroment, which you can construct and activate using

```
python -m venv {venv_name}

source {venv_name}/bin/activate
```

You can then install the required modules with `pip`

```
pip install numpy scipy pygam astropy matplotlib h5py cmasher
```

The processing scripts and some plots require `CREST`, which you can find [here](https://github.com/jackcturner/crest).

## Usage

Scripts will require some subset of the catalogue, number count table or IGL table data which you can download through [Harvard Dataverse](https://dataverse.harvard.edu/dataverse/flags). Some scripts require images or individual variation catalogues, which you will need to request. 

To run a script, navigate into the parent `flags_counts` directory and run

```
python -m flags_counts.{component}.{script}
```

For example

```
python -m flags_counts.plotting.plot_obs_counts
```