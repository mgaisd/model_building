#!/bin/bash
# Plots of the FCDC Lambda / probVector scan (samples from configs/model_fcdc_scan.py)
# usage: studies/fcdc_scan/make_plots.sh [sample directory] [output directory]
set -e
SAMPLES=${1:-${FCDC_SAMPLES:-models/fcdc}}
OUT=${2:-plots/fcdc_scan}
PLOT="python $(dirname "$0")/plot_scan.py --samples $SAMPLES"
THRESHOLD=1.52  # mpi/Lambda where mrho = 2 mpi: 2-body below, 3-body above

# Lambda scan within each regime, complete model
$PLOT --outdir $OUT/lambda_2body --vary mpi_over_scale --ref 0.6 --fix spectrum=fcdc pvector=0.333 mpi_over_scale=0.3,0.6,1.0,1.4
$PLOT --outdir $OUT/lambda_3body --vary mpi_over_scale --ref 1.7 --fix spectrum=fcdc pvector=0.333 mpi_over_scale=1.6,1.7,2.0,2.5

# probVector scan at one mpi/Lambda per regime, complete model
$PLOT --outdir $OUT/pvector_2body --vary pvector --ref 0.333 --fix spectrum=fcdc mpi_over_scale=0.6
$PLOT --outdir $OUT/pvector_3body --vary pvector --ref 0.333 --fix spectrum=fcdc mpi_over_scale=1.7

# simplified vs complete model at each mpi/Lambda
$PLOT --outdir $OUT/complete_vs_simplified --vary spectrum --ref fcdc --per mpi_over_scale --fix pvector=0.333

# means vs mpi/Lambda and vs probVector, both models
$PLOT --outdir $OUT/trends_mpi_over_scale --vary mpi_over_scale --group spectrum --fix pvector=0.333 --plots trends --vline $THRESHOLD
$PLOT --outdir $OUT/trends_pvector --vary pvector --group spectrum mpi_over_scale --fix mpi_over_scale=0.6,1.7 --plots trends
