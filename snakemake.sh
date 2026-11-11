#!/bin/bash

# Run
snakemake -p annotate_summary map_back manhattan_plots enrichment_plots qq_plots heritability tree wg_metrics panfeed --cores 64 --use-conda
