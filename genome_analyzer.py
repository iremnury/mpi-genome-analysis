# authors İremnur Yıldız and Yiğit Özel
# parallel genome analysis with MPI for CMPE 300 Project 2

import argparse
from mpi4py import MPI

INIT = 10
DATA = 11
STOP = 12
RESULT = 13


# read IDs and raw DNA
# keep motifs in order
def read_inputs(seq_file, motif_file):
    sequences = []
    with open(seq_file, encoding="utf-8-sig") as file:
        for line in file:
            line = line.strip()
            if not line:
                continue
            parts = line.split(maxsplit=1)
            seq_id = parts[0]
            dna = ""
            if len(parts) == 2:
                dna = parts[1]
            sequences.append((seq_id, dna))

    motifs = []
    with open(motif_file, encoding="utf-8-sig") as file:
        for line in file:
            motif = line.strip().upper()
            if motif:
                motifs.append(motif)
    return sequences, motifs


# keep valid bases in uppercase
def clean_dna(dna):
    cleaned = ""
    for base in dna.upper():
        if base in "ACGT":
            cleaned += base
    return cleaned


# allow up to one mismatch
def fingerprint(dna, motifs):
    counts = []
    length = len(motifs[0])
    for motif in motifs:
        count = 0
        for start in range(len(dna) - length + 1):
            mismatches = 0
            for j in range(length):
                if dna[start + j] != motif[j]:
                    mismatches += 1
                    if mismatches > 1:
                        break
            if mismatches <= 1:
                count += 1
        counts.append(count)
    return counts


# count matches and matching sequences
def add_fingerprint(tmf, sp, counts):
    for j in range(len(counts)):
        tmf[j] += counts[j]
        if counts[j] > 0:
            sp[j] += 1


# use three workers per group
# pass data to the next worker
# send totals after the last packet
def run_pipeline_worker(comm, rank, motifs):
    stage = (rank - 1) % 3
    if stage == 0:
        prev_rank = 0
    else:
        prev_rank = rank - 1
    next_rank = rank + 1
    tmf = [0] * len(motifs)
    sp = [0] * len(motifs)

    status = MPI.Status()
    packet = comm.recv(source=prev_rank, tag=MPI.ANY_TAG, status=status)

    while status.Get_tag() != STOP:
        if stage == 0:
            cleaned = []
            for seq_id, dna in packet:
                cleaned.append((seq_id, clean_dna(dna)))
            comm.send(cleaned, dest=next_rank, tag=DATA)
        elif stage == 1:
            results = []
            for seq_id, dna in packet:
                counts = fingerprint(dna, motifs)
                results.append((seq_id, counts))
            comm.send(results, dest=next_rank, tag=DATA)
        else:
            for seq_id, counts in packet:
                add_fingerprint(tmf, sp, counts)

        packet = comm.recv(source=prev_rank, tag=MPI.ANY_TAG, status=status)

    if stage < 2:
        comm.send(None, dest=next_rank, tag=STOP)
    else:
        comm.send((tmf, sp), dest=0, tag=RESULT)


# split sequences into blocks
# use small packets
# take turns sending packets
def run_pipeline_manager(comm, sequences, motifs, pipelines):
    blocks = []
    packet_sizes = []
    start = 0
    block_size = len(sequences) // pipelines
    extra = len(sequences) % pipelines

    for p in range(pipelines):
        size = block_size
        if p < extra:
            size += 1
        block = sequences[start:start + size]
        blocks.append(block)
        start += size

        packet_size = len(block) // 10
        if packet_size == 0:
            packet_size = 1
        packet_sizes.append(packet_size)

    positions = [0] * pipelines
    active = list(range(pipelines))
    while active:
        remaining = []
        for p in active:
            block = blocks[p]
            packet_size = packet_sizes[p]
            first_rank = 1 + 3 * p
            start = positions[p]
            if start < len(block):
                packet = block[start:start + packet_size]
                comm.send(packet, dest=first_rank, tag=DATA)
                positions[p] += packet_size
                remaining.append(p)
            else:
                comm.send(None, dest=first_rank, tag=STOP)
        active = remaining

    tmf = [0] * len(motifs)
    sp = [0] * len(motifs)
    for p in range(pipelines):
        last_rank = 3 + 3 * p
        result = comm.recv(source=last_rank, tag=RESULT)
        local_tmf = result[0]
        local_sp = result[1]
        for j in range(len(motifs)):
            tmf[j] += local_tmf[j]
            sp[j] += local_sp[j]
    return tmf, sp


# print results in motif order
def print_results(motifs, tmf, sp):
    print("Total Motif Frequency (TMF)")
    for j in range(len(motifs)):
        print(f"{motifs[j]}: {tmf[j]}")
    print("\nSequence Prevalence (SP)")
    for j in range(len(motifs)):
        print(f"{motifs[j]}: {sp[j]}")


# tags for MPI messages
P1_TAG_MOTIFS = 0
P1_TAG_TASK = 1
P1_TAG_RESULT = 2
P1_TAG_STOP = 3


def p1_read_sequences(file_path):
    # read IDs and DNA in order
    sequences = []

    with open(file_path, "r", encoding="utf-8") as input_file:
        for line in input_file:
            # skip empty lines
            if not line.strip():
                continue

            # keep spaces inside the DNA
            sequence_id, raw_dna = line.strip().split(maxsplit=1)

            # pair each ID with its DNA
            sequences.append((sequence_id, raw_dna))

    return sequences

def p1_read_motifs(file_path):
    # read motifs in order
    motifs = []

    with open(file_path, "r", encoding="utf-8") as input_file:
        for line in input_file:
            # trim spaces and line breaks
            motif = line.strip()

            # skip empty motifs
            if motif:
                motifs.append(motif)

    return motifs


def p1_preprocess_sequence(raw_dna):
    # keep valid bases in uppercase
    cleaned_bases = []

    for base in raw_dna.upper():
        # keep only valid bases
        if base in "ACGT":
            cleaned_bases.append(base)

    return "".join(cleaned_bases)


def p1_count_motif_matches(cleaned_dna, motif):
    # allow up to one mismatch
    motif_length = len(motif)
    match_count = 0

    # move one base at a time
    for start in range(len(cleaned_dna) - motif_length + 1):
        mismatches = 0

        # compare each base
        for offset in range(motif_length):
            if cleaned_dna[start + offset] != motif[offset]:
                mismatches += 1

                # stop after two mismatches
                if mismatches > 1:
                    break

        if mismatches <= 1:
            match_count += 1

    return match_count

def p1_create_fingerprint(cleaned_dna, motifs):
    # list match counts in motif order
    fingerprint = []

    for motif in motifs:
        # count matches for this motif
        match_count = p1_count_motif_matches(cleaned_dna, motif)
        fingerprint.append(match_count)

    return fingerprint

def p1_calculate_global_metrics(fingerprints, motif_count):
    # count matches and matching sequences
    total_motif_frequency = [0] * motif_count
    sequence_prevalence = [0] * motif_count

    for fingerprint in fingerprints:
        for motif_index in range(motif_count):
            match_count = fingerprint[motif_index]

            # add all matches
            total_motif_frequency[motif_index] += match_count

            # count each matching sequence once
            if match_count > 0:
                sequence_prevalence[motif_index] += 1

    return total_motif_frequency, sequence_prevalence

def p1_print_results(motifs, total_motif_frequency, sequence_prevalence):
    # print Pattern 1 results
    print_results(motifs, total_motif_frequency, sequence_prevalence)


def p1_worker(comm):
    # process sequences until told to stop
    # get the motifs once
    motifs = comm.recv(source=0, tag=P1_TAG_MOTIFS)
    status = MPI.Status()

    while True:
        # wait for work or a stop signal
        task = comm.recv(
            source=0,
            tag=MPI.ANY_TAG,
            status=status
        )

        if status.Get_tag() == P1_TAG_STOP:
            break

        sequence_id, raw_dna = task

        # check one sequence
        cleaned_dna = p1_preprocess_sequence(raw_dna)
        fingerprint = p1_create_fingerprint(cleaned_dna, motifs)

        # send the result back
        comm.send(
            (sequence_id, fingerprint),
            dest=0,
            tag=P1_TAG_RESULT
        )

def p1_manager(comm, sequences, motifs):
    # send tasks and collect results
    process_count = comm.Get_size()
    next_sequence_index = 0
    fingerprints = []

    # send motifs to each worker
    for worker_rank in range(1, process_count):
        comm.send(motifs, dest=worker_rank, tag=P1_TAG_MOTIFS)

    # send the first tasks
    for worker_rank in range(1, process_count):
        if next_sequence_index < len(sequences):
            comm.send(
                sequences[next_sequence_index],
                dest=worker_rank,
                tag=P1_TAG_TASK
            )
            next_sequence_index += 1
        else:
            # stop idle workers
            comm.send(None, dest=worker_rank, tag=P1_TAG_STOP)

    status = MPI.Status()

    # collect each result
    while len(fingerprints) < len(sequences):
        sequence_id, fingerprint = comm.recv(
            source=MPI.ANY_SOURCE,
            tag=P1_TAG_RESULT,
            status=status
        )

        fingerprints.append(fingerprint)
        worker_rank = status.Get_source()

        # send the next sequence
        if next_sequence_index < len(sequences):
            comm.send(
                sequences[next_sequence_index],
                dest=worker_rank,
                tag=P1_TAG_TASK
            )
            next_sequence_index += 1
        else:
            # stop the worker
            comm.send(None, dest=worker_rank, tag=P1_TAG_STOP)

    # get totals and print results
    total_motif_frequency, sequence_prevalence = (
        p1_calculate_global_metrics(fingerprints, len(motifs))
    )

    p1_print_results(
        motifs,
        total_motif_frequency,
        sequence_prevalence
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--seq", required=True)
    parser.add_argument("--motifs", required=True)
    parser.add_argument("--pattern", required=True, type=int, choices=[1, 2, 3])
    args = parser.parse_args()

    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
    size = comm.Get_size()

    # check the process count
    error = None
    if args.pattern == 1 and size < 3:
        error = "Pattern 1 requires at least 3 processes."
    elif args.pattern == 2 and size != 4:
        error = "Pattern 2 requires exactly 4 processes."
    elif args.pattern == 3 and (size < 7 or (size - 1) % 3 != 0):
        error = "Pattern 3 requires 1 + 3i processes, with i >= 2."
    if error is not None:
        if rank == 0:
            print(f"Error: {error}")
        return

    # use the task pool
    # exit after Pattern 1
    if args.pattern == 1:
        if rank == 0:
            sequences = p1_read_sequences(args.seq)
            motifs = p1_read_motifs(args.motifs)
            p1_manager(comm, sequences, motifs)
        else:
            p1_worker(comm)
        return

    # use pipelines for Patterns 2 and 3

    if rank == 0:
        inputs = read_inputs(args.seq, args.motifs)
        sequences = inputs[0]
        motifs = inputs[1]
        for worker in range(1, size):
            comm.send(motifs, dest=worker, tag=INIT)
    else:
        motifs = comm.recv(source=0, tag=INIT)

    if rank == 0:
        if args.pattern == 2:
            pipelines = 1
        else:
            pipelines = (size - 1) // 3
        result = run_pipeline_manager(comm, sequences, motifs, pipelines)
        tmf = result[0]
        sp = result[1]
        print_results(motifs, tmf, sp)
    else:
        run_pipeline_worker(comm, rank, motifs)


if __name__ == "__main__":
    main()
