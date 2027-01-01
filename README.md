# Parallel genome analysis with MPI

We implemented three MPI scheduling strategies for the same sequence analysis task. Each strategy processes the same records and produces two totals per motif. We used those totals to check whether changing the distribution of work affected the result.

## What the program measures

In the course dataset, the first motif produced **642 matches across 118 of 120 records**. These numbers answer different questions.

| Metric | Meaning | Contribution of one record with four matches |
| --- | --- | ---: |
| Total Motif Frequency (TMF) | How many matches occur across the dataset? | 4 |
| Sequence Prevalence (SP) | How many records contain at least one match? | 1 |

Our [Python implementation](genome_analyzer.py) keeps both sets of totals in the original motif order. That lets us compare the output of every strategy entry by entry.

## How we distributed the work

Rank 0 coordinates each run. What changes is the unit of work assigned to the other ranks.

| Pattern | MPI processes | How work moves |
| --- | --- | --- |
| 1 · Dynamic task pool | At least 3 | A worker processes a complete record. The manager assigns it the next available record as soon as it returns a result. |
| 2 · Linear pipeline | Exactly 4 | Three workers handle preparation, counting and aggregation in sequence. Batches move between stages. |
| 3 · Parallel pipelines | 7, 10, 13, … | The manager partitions the records across two or more three-worker pipelines and merges their partial totals. |

The task pool lets faster workers take on more records. In a pipeline, each worker keeps a fixed role, so several batches can be at different stages at once. With multiple pipelines, we also had to ensure that each partial total reached the manager exactly once.

## Checking the results

We compared the task pool with a serial reference, then compared all three MPI outputs on **120 records and eight motifs**. The task pool ran with 3 and 5 processes, the linear pipeline with 4, and the parallel pipelines with 7 and 10. All configurations agreed on both metrics for every motif.

These checks establish agreement on the benchmark. Ranking the strategies by speed would require timing them under comparable conditions.

## Run the course benchmark

Use Python 3, an MPI runtime such as Open MPI and [mpi4py](requirements.txt). Place the original course files in `course-data/` at the repository root. The input files are excluded from Git.

- `sequences.txt` contains one record per line, with an identifier followed by sequence text.
- `motifs.txt` contains one uppercase motif per line. The pipeline implementations assume a nonempty list of equal-length motifs.

```bash
python3 -m pip install -r requirements.txt
mpiexec -n 3 python3 genome_analyzer.py --pattern 1 --seq course-data/sequences.txt --motifs course-data/motifs.txt
mpiexec -n 4 python3 genome_analyzer.py --pattern 2 --seq course-data/sequences.txt --motifs course-data/motifs.txt
mpiexec -n 7 python3 genome_analyzer.py --pattern 3 --seq course-data/sequences.txt --motifs course-data/motifs.txt
```

## Credits

İremnur Yıldız and Yiğit Özel · Boğaziçi University · CMPE 300 · Fall 2026

We worked together on the parallel designs, integrated the three strategies into one program and checked their outputs against each other.
