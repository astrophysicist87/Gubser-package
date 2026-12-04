#!/usr/bin/env bash

bash compile.sh

./gubser > results.dat

python plot_results.py results.dat
