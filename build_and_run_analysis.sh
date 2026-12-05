#!/usr/bin/env bash

# set up conda environment with a suitable name
# if it doesn't already exist (default name: "gubser")
ENV_NAME="gubser"

# source conda and check if environment already exists
source ${CONDA_PREFIX}/etc/profile.d/conda.sh

if conda info --envs | grep -q "\b${ENV_NAME}\b"; then
    echo "Environment '${ENV_NAME}' exists."
else
    echo "Environment '${ENV_NAME}' does not exist."
    conda env create -f environment.yml -n ${ENV_NAME}
fi

# activate the environment
conda activate ${ENV_NAME}

# build the code(s)
bash compile.sh

# run the analysis
./gubser > results.dat

# plot results
python plot_results.py results.dat

# finally, deactivate environment
conda deactivate
