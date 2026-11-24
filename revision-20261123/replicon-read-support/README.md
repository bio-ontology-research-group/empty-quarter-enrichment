# Read support for the C-27.9 secondary replicon

ONT reads of culture C-27 were mapped (minimap2 2.31, `-cx map-ont --secondary=no`) to the C-27 Flye assembly in
which contig_261 was rotated by 20 kb, so that the junction of the circular contig lies inside the sequence.
`span.py` counts primary alignments with mapping quality of at least 20 on contig_261. The interval from kdpFABC
to ectABC is positions 84,000 to 137,000 of the contig (Table S41). Run on IBEX as Slurm job 56208970
(`span.sbatch`); `replicon_read_support.tsv` is its output.
