#!/bin/bash

# День 4



cd ~/chromatin_course_work/OMICS_course_spring_2026/day4_WGBS_practice |

python3 scripts/download_bismark_data.py

ls -lh data/bismark/*.cov.gz

echo "  notebooks/bismark_qc_and_methylation_values.ipynb"
echo "  notebooks/create_bigwig_tracks_for_igv.ipynb"
echo "  notebooks/integrate_methylation_with_h3k27ac.ipynb"
