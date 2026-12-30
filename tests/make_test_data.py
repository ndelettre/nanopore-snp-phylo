#!/usr/bin/env python3
"""
make_test_data.py — Génère le jeu de test synthétique du pipeline.
================================================================================
    POURQUOI un jeu synthétique plutôt que des données réelles : un génome
    bactérien réel (~4 Mb) et ses lectures pèsent trop lourd pour un dépôt git,
    et leur provenance clinique interdit de les publier. Des génomes de 50 kb
    suffisent à exercer toute la chaîne (assemblage, SNPs, arbre, rapport) en
    quelques minutes.

    POURQUOI un générateur plutôt que des FASTQ versionnés : les lectures
    pèsent plusieurs Mo, alors que le générateur tient en quelques ko. Le tirage
    est à graine fixe (SEED) : deux exécutions produisent des fichiers
    identiques, donc le jeu reste reproductible sans être versionné.

    Structure produite dans tests/data/ :
      genomes/      → les 4 génomes de référence (versionnés, servent d'attendu)
      fastq/        → les lectures ONT simulées (non versionnées, régénérables)
      reference.fasta → souche de référence pour --reference_fasta

    Les 4 souches couvrent les cas que le pipeline doit savoir traiter :
      souche_A  → souche de base
      souche_B  → 12 SNPs de A : cas épidémique, sous le seuil de transmission
      souche_C  → ~100 SNPs de A : souche non apparentée
      souche_D_fragmentee → C avec une région de 12 kb délétée. Les loci de
                  cette région manquent dans l'alignement « tous les SNPs » :
                  c'est le cas qui met en évidence le dénominateur variable
                  des distances (constat M1).

Usage :
    python3 tests/make_test_data.py [--outdir tests/data] [--depth 40]
"""

import argparse
import gzip
import os
import random

# Graine fixe : le jeu de test doit être identique d'une exécution à l'autre,
# sinon un échec de CI ne serait pas reproductible.
SEED = 20261229

GENOME_SIZE = 50_000
GC_CONTENT = 0.29        # proche de Clostridioides difficile
DELETION_SIZE = 12_000   # région absente de souche_D_fragmentee

# Profil des lectures : R10.4.1 / Kit 14 en basecalling SUP.
MEAN_READ_LEN = 5_000
MIN_READ_LEN = 1_200     # au-dessus de params.min_length (1000) du profil test
ERROR_RATE = 0.015       # ~Q18, ordre de grandeur du SUP actuel
QUALITY_CHAR = "I"       # Q40 : on ne teste pas le filtrage qualité ici


def random_genome(rng, size):
    """Séquence aléatoire au GC voulu."""
    at = "AT"
    gc = "GC"
    return "".join(
        rng.choice(gc) if rng.random() < GC_CONTENT else rng.choice(at)
        for _ in range(size)
    )


def apply_snps(rng, sequence, n_snps):
    """Applique n_snps substitutions à des positions distinctes."""
    seq = list(sequence)
    positions = rng.sample(range(len(seq)), n_snps)
    for pos in positions:
        alternatives = [b for b in "ACGT" if b != seq[pos]]
        seq[pos] = rng.choice(alternatives)
    return "".join(seq), sorted(positions)


def simulate_reads(rng, genome, depth, sample_id):
    """
    Lectures ONT simulées : longueurs variables, erreurs de substitution et
    d'indel, orientation aléatoire. On ne cherche pas le réalisme du modèle
    d'erreur, seulement des lectures que Flye et Medaka savent assembler.
    """
    complement = str.maketrans("ACGT", "TGCA")
    target_bases = len(genome) * depth
    produced = 0
    reads = []
    index = 0

    while produced < target_bases:
        # Longueur exponentielle, tronquée au minimum utile
        length = max(MIN_READ_LEN, int(rng.expovariate(1.0 / MEAN_READ_LEN)))
        length = min(length, len(genome))
        start = rng.randrange(0, len(genome) - length + 1)
        fragment = genome[start:start + length]

        # Brin aléatoire : les lectures ONT viennent des deux brins
        if rng.random() < 0.5:
            fragment = fragment.translate(complement)[::-1]

        bases = []
        for base in fragment:
            roll = rng.random()
            if roll < ERROR_RATE * 0.5:          # substitution
                bases.append(rng.choice([b for b in "ACGT" if b != base]))
            elif roll < ERROR_RATE * 0.8:        # délétion
                continue
            elif roll < ERROR_RATE:              # insertion
                bases.append(base)
                bases.append(rng.choice("ACGT"))
            else:
                bases.append(base)
        read = "".join(bases)

        index += 1
        reads.append((f"{sample_id}_read{index}", read))
        produced += len(read)

    return reads


def write_fasta(path, name, sequence, width=70):
    with open(path, "w") as handle:
        handle.write(f">{name}\n")
        for i in range(0, len(sequence), width):
            handle.write(sequence[i:i + width] + "\n")


def write_fastq_gz(path, reads):
    with gzip.open(path, "wt") as handle:
        for name, seq in reads:
            handle.write(f"@{name}\n{seq}\n+\n{QUALITY_CHAR * len(seq)}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--outdir", default=os.path.join(os.path.dirname(__file__), "data"))
    parser.add_argument("--depth", type=int, default=40,
                        help="Profondeur de séquençage simulée (défaut : 40X)")
    parser.add_argument("--genomes-only", action="store_true",
                        help="N'écrire que les génomes, sans simuler les lectures")
    args = parser.parse_args()

    rng = random.Random(SEED)

    genomes_dir = os.path.join(args.outdir, "genomes")
    fastq_dir = os.path.join(args.outdir, "fastq")
    os.makedirs(genomes_dir, exist_ok=True)
    os.makedirs(fastq_dir, exist_ok=True)

    # ── Génome ancestral et souches dérivées ─────────────────────────────────
    ancestor = random_genome(rng, GENOME_SIZE)

    souche_a, _ = apply_snps(rng, ancestor, 5)
    souche_b, _ = apply_snps(rng, souche_a, 12)    # cas épidémique
    souche_c, _ = apply_snps(rng, ancestor, 100)   # souche non apparentée

    # souche_D : même fond génétique que C, mais privée d'une région. Les loci
    # de cette région sont absents de son alignement → dénominateur réduit.
    cut = (GENOME_SIZE - DELETION_SIZE) // 2
    souche_d = souche_c[:cut] + souche_c[cut + DELETION_SIZE:]

    # Référence externe : encore plus éloignée, pour --reference_fasta
    reference, _ = apply_snps(rng, ancestor, 400)

    strains = {
        "souche_A": souche_a,
        "souche_B": souche_b,
        "souche_C": souche_c,
        "souche_D_fragmentee": souche_d,
    }

    for name, seq in strains.items():
        write_fasta(os.path.join(genomes_dir, f"{name}.fasta"), name, seq)
    write_fasta(os.path.join(args.outdir, "reference.fasta"), "reference_externe", reference)

    print(f"Génomes écrits dans {genomes_dir}/ ({len(strains)} souches)")
    print(f"  souche_A  : {len(souche_a):,} pb (souche de base)")
    print(f"  souche_B  : {len(souche_b):,} pb (12 SNPs de A)")
    print(f"  souche_C  : {len(souche_c):,} pb (~100 SNPs de A)")
    print(f"  souche_D_fragmentee : {len(souche_d):,} pb (C moins {DELETION_SIZE:,} pb)")
    print(f"  reference_externe   : {len(reference):,} pb")

    if args.genomes_only:
        return

    # ── Lectures simulées ────────────────────────────────────────────────────
    for name, seq in strains.items():
        reads = simulate_reads(rng, seq, args.depth, name)
        path = os.path.join(fastq_dir, f"{name}.fastq.gz")
        write_fastq_gz(path, reads)
        total = sum(len(r) for _, r in reads)
        print(f"{path} : {len(reads):,} lectures, {total / len(seq):.1f}X")


if __name__ == "__main__":
    main()
