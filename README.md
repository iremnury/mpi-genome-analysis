# Comparing MPI scheduling strategies

This project compares three ways of distributing the same sequence-processing workload. It reports **total motif frequency** (all matching windows) and **sequence prevalence** (records with one or more matches). One record can contribute many times to the first metric and only once to the second.

| Pattern | Rank layout | Scheduling |
| --- | --- | --- |
| 1 · Dynamic task pool | One manager and at least two workers | The next record goes to whichever worker finishes first |
| 2 · Linear pipeline | One manager and three stage workers | Batches pass through three fixed stages |
| 3 · Parallel pipelines | One manager and two or more groups of three | Independent pipelines process blocks and return partial totals |

## Running the course benchmark

Use Python 3, an MPI installation such as Open MPI and [mpi4py](requirements.txt). The course inputs are kept locally in `course-data/` and excluded from version control. For a fresh checkout, supply the original `sequences.txt` and `motifs.txt` there. The comparison assumes nonempty, equal-length uppercase motifs and one ID followed by sequence text per record.

```bash
mpiexec -n 3 python3 genome_analyzer.py --pattern 1 --seq course-data/sequences.txt --motifs course-data/motifs.txt
mpiexec -n 4 python3 genome_analyzer.py --pattern 2 --seq course-data/sequences.txt --motifs course-data/motifs.txt
mpiexec -n 7 python3 genome_analyzer.py --pattern 3 --seq course-data/sequences.txt --motifs course-data/motifs.txt
```

The course runs agreed for all eight motifs across 120 records. For example, the first motif appeared 642 times across 118 records. Agreement checks the output, while performance comparisons would require separate timing measurements.

## Credits

İremnur Yıldız and Yiğit Özel · Boğaziçi University · CMPE 300 · Fall 2026

İremnur implemented the dynamic task pool, integrated it into the shared program and checked the results against a serial implementation. Yiğit implemented both pipeline variants, including packet distribution, termination and result aggregation.
