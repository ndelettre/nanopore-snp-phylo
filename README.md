# nanopore-snp-phylo

Pipeline de génomique comparative bactérienne pour données Oxford Nanopore MinION — compatible EPI2ME.

## Description

Ce pipeline analyse des souches bactériennes séquencées sur MinION (R10.4.1, kit RBK114) et produit :
- Un rapport HTML interactif avec arbre phylogénétique, matrice de distances SNP, contrôle qualité, identification taxonomique et typage MLST
- Un rapport MultiQC agrégeant les métriques de qualité de toutes les étapes

### Workflow

```
CHOPPER  → NANOSTAT ──────────────────────────────────────────────── MULTIQC
         → KRAKEN2 → BRACKEN (identification taxonomique)                 ↑
         → FLYE → MEDAKA → QUALIMAP ────────────────────────────────────┤
                         → QUAST ────────────────────────────────────────┤
                         → MLST ─────────────────────────────────────────┤
                         → CHECKM2 ──────────────────────────────────────┤
                         → KSNP4 → IQTREE ×2 → PHYLO_REPORT ×2 (tous les SNPs / SNPs core)
```

## Prérequis

- [Nextflow](https://www.nextflow.io/) ≥ 22.10.0
- [Docker](https://www.docker.com/)
- Base de données Kraken2 PlusPF-16 (~15 GB sur disque et en RAM), avec ses fichiers `databaseXXXmers.kmer_distrib` pour Bracken (inclus dans les bases préconstruites)
- Base de données CheckM2 (~2 GB)

### Téléchargement des bases de données

```bash
# Kraken2 PlusPF-16 (version du 26/06/2026 ; nécessite 20 GB de RAM par tâche Kraken2)
mkdir -p /data/databases/kraken2/kraken2_db
cd /data/databases/kraken2/kraken2_db
wget https://genome-idx.s3.amazonaws.com/kraken/k2_pluspf_16_GB_20260626.tar.gz
tar -xzf k2_pluspf_16_GB_20260626.tar.gz
rm k2_pluspf_16_GB_20260626.tar.gz

# CheckM2
# (crée /data/databases/CheckM2_database/uniref100.KO.1.dmnd)
mkdir -p /data/databases
docker run --rm -v /data/databases:/data staphb/checkm2:1.0.2 \
    checkm2 database --download --path /data
```

## Installation

### Via EPI2ME Desktop

1. Ouvrir EPI2ME Desktop
2. **Workflows** → **Import Local Workflow** → sélectionner ce dossier
3. Ou importer depuis GitHub : `ndelettre/nanopore-snp-phylo`

### En ligne de commande

```bash
nextflow run ndelettre/nanopore-snp-phylo \
    --fastq_dir /chemin/vers/fastq \
    --kraken_db /data/databases/kraken2/kraken2_db \
    --checkm2_db /data/databases/CheckM2_database/uniref100.KO.1.dmnd \
    --outdir output
```

## Paramètres

### Entrées / Sorties

| Paramètre | Description | Défaut |
|-----------|-------------|--------|
| `fastq_dir` | Dossier contenant les FASTQ (un fichier par barcode) | **obligatoire** |
| `kraken_db` | Dossier de la base Kraken2 | `/data/databases/kraken2/kraken2_db` |
| `checkm2_db` | Chemin vers le fichier `uniref100.KO.1.dmnd` | `/data/databases/CheckM2_database/uniref100.KO.1.dmnd` |

> **Ces deux chemins par défaut sont ceux de la station de travail du
> laboratoire.** Les bases pèsent plusieurs Go et ne peuvent pas accompagner le
> dépôt : sur une autre machine, il faut les télécharger (voir plus haut) puis
> passer leur emplacement au lancement, sans éditer la configuration.
>
> ```bash
> nextflow run main.nf --fastq_dir ... \
>     --kraken_db /chemin/vers/kraken2_db \
>     --checkm2_db /chemin/vers/uniref100.KO.1.dmnd
> ```
| `outdir` | Dossier de sortie des rapports HTML | `output` |
| `resultsdir` | Dossier de sortie des fichiers intermédiaires | `results` |
| `reference_fasta` | Optionnel : assemblage de référence (FASTA non compressé) ajouté au MLST et à kSNP4. Le nom du fichier jusqu'au premier point devient le nom de la souche | — |

### Filtrage des reads

| Paramètre | Description | Défaut |
|-----------|-------------|--------|
| `min_length` | Longueur minimale des reads (bp) | `1000` |
| `min_quality` | Score de qualité minimum (Phred) | `10` |

### Assemblage et polissage

| Paramètre | Description | Défaut |
|-----------|-------------|--------|
| `genome_size` | Taille estimée du génome pour Flye | `5m` |
| `medaka_model` | Modèle Medaka selon la flowcell et le basecalling | `r1041_e82_400bps_bacterial_methylation` |

Modèles Medaka disponibles :

| Flowcell | Kit | Mode | Modèle |
|----------|-----|------|--------|
| R10.4.1 | Kit 14 | ADN bactérien natif (méthylation) | `r1041_e82_400bps_bacterial_methylation` |
| R10.4.1 | Kit 14 | SUP | `r1041_e82_400bps_sup_v5.2.0` |
| R10.4.1 | Kit 14 | SUP | `r1041_e82_400bps_sup_v5.0.0` |
| R10.4.1 | Kit 14 | HAC | `r1041_e82_400bps_hac_v5.2.0` |
| R10.4.1 | Kit 14 | SUP | `r1041_e82_400bps_sup_v4.3.0` |
| R10.4.1 | Kit 14 | HAC | `r1041_e82_400bps_hac_v4.3.0` |

### Phylogénie

| Paramètre | Description | Défaut |
|-----------|-------------|--------|
| `bootstrap` | Activer l'ultrafast bootstrap IQ-TREE (désactivé automatiquement en dessous de 4 souches) | `false` |
| `kmer_size` | Taille des k-mers de kSNP4 (13 à 31) | `19` |
| `min_compared_fraction` | Seuil de signalement des paires de la matrice SNP | `0.9` |

> **`kmer_size` doit rester constant d'un run à l'autre.** Les distances SNP ne
> sont comparables entre deux runs d'une même investigation qu'à k identique :
> changer cette valeur en cours de surveillance invalide la comparaison avec
> les runs antérieurs.
>
> 19 est la valeur usuelle pour une bactérie de quelques Mb. `Kchooser4`, fourni
> avec kSNP4, retient le k pour lequel plus de 99 % des k-mers du génome de
> longueur médiane sont uniques en son sein : le critère porte sur la taille et
> le contenu en répétitions du génome, pas sur la diversité du lot, et sort donc
> quasiment toujours la même valeur pour des souches d'une même espèce.
>
> Monter k n'est pas neutre en Nanopore : kSNP4 exige une correspondance exacte
> du k-mer sauf à sa position centrale, et une erreur résiduelle de Medaka dans
> l'un des flancs fait perdre le locus pour cette souche. Les flancs s'allongent
> avec k.

## Sorties

```
output/                          ← Rapports visibles dans EPI2ME
├── report_all_snps.html         ← Rapport phylogénétique (tous les SNPs)
├── report_core_snps.html        ← Rapport phylogénétique (SNPs core)
├── multiqc_report.html          ← Rapport QC agrégé (NanoStat avant/après, Qualimap, QUAST, CheckM2)
├── pipeline_report.html         ← Métriques d'exécution Nextflow
└── pipeline_timeline.html       ← Chronologie d'exécution

results/                         ← Fichiers intermédiaires
├── chopper/                     ← Reads filtrés
├── nanostat/                    ← Statistiques qualité des reads, avant et après filtrage
├── kraken2/                     ← Rapports taxonomiques
├── bracken/                     ← Abondances réestimées au rang espèce
├── flye/                        ← Assemblages bruts et leur assembly_info.txt
├── medaka/                      ← Assemblages polishés
├── qualimap/                    ← QC du mapping BAM
├── quast/                       ← QC structurel des assemblages
├── mlst/                        ← Typage MLST
├── checkm2/                     ← Complétude et contamination
├── ksnp4/                       ← Alignements SNP
└── iqtree/                      ← Arbres phylogénétiques (un par rapport)
```

### Rapport phylogénétique

Chaque rapport HTML contient :
- **Contrôle qualité** — tableau par souche avec statut OK/NOK selon :
  - ≥95% de l'**assemblage** couvert à ≥30X (Qualimap, lectures remappées sur l'assemblage poli). Le dénominateur est l'assemblage obtenu, pas le génome attendu : c'est la complétude CheckM2 qui dit quelle part du génome a été reconstruite
  - Complétude ≥99% (CheckM2)
  - Contamination <1% (CheckM2)
- **Identification taxonomique** — espèces >1% par barcode (Kraken2 + Bracken). Bracken réattribue à l'espèce les reads que Kraken2 laisse au rang genre ; il utilise la plus grande longueur de read disponible dans la base (300 pb pour les bases préconstruites)
- **Typage MLST** — séquence type et allèles (schéma auto-détecté via PubMLST)
- **Arbre phylogénétique** — ML enraciné au midpoint, avec valeurs d'ultrafast bootstrap si `--bootstrap` est activé (fiables à partir de 95)
- **Matrice de distances SNP** — distances pairwise en nombre de SNPs. Les statistiques (min / moyenne / max) portent sur les échantillons du run, sans la référence

### Lire les distances SNP

Une position où l'un des deux génomes n'a pas de base (`N` ou `-`) ne peut pas
être comparée : elle n'entre pas dans la distance. Le nombre de positions
comparées varie donc d'une paire à l'autre, et deux distances ne sont pas
toujours directement comparables — 12 SNPs sur 900 positions et 12 SNPs sur
1500 positions ne disent pas la même chose. Le cas le plus délicat est la case
à 0 SNP, qui ne distingue pas « identiques sur tout l'alignement » de
« identiques sur ce qu'on a pu comparer ».

Le rapport rend donc ce dénominateur visible :

- l'infobulle de chaque case donne « X SNPs sur Y positions comparées » ;
- une paire comparée sur moins de 90 % du nombre maximal de positions est
  marquée d'un astérisque, et une note sous la matrice les énumère ;
- la colonne **Positions alignées** du tableau QC donne, par souche, le nombre
  de positions qu'elle apporte à l'alignement — c'est la cause, par souche, de
  ce que la matrice signale par paire.

Le seuil se règle avec `--min_compared_fraction` (défaut `0.9`). Les distances
elles-mêmes ne sont pas normalisées : le nombre brut de SNPs reste la grandeur
attendue en épidémiologie.

Ce point ne concerne que `report_all_snps.html`. Dans l'alignement core, un
locus n'est retenu que s'il est présent dans toutes les souches : toutes les
paires y sont comparées sur le même nombre de positions.

Le rapport est autonome : il s'ouvre et s'affiche sans connexion internet.

Deux rapports sont produits, chacun avec son propre arbre IQ-TREE :
- `report_all_snps.html` — basé sur tous les SNPs détectés par kSNP4 (`SNPs_all_matrix.fasta`). Les positions manquantes sont ignorées paire par paire : c'est la référence pour les distances entre souches, notamment avec une souche de référence éloignée
- `report_core_snps.html` — basé sur les SNPs core (présents dans toutes les souches). Plus conservateur, mais une souche éloignée réduit le génome commun et peut sous-estimer les distances entre les autres souches. Il n'est pas produit s'il n'y a aucun SNP core

## Tests

Le dépôt contient un jeu de test synthétique : quatre souches de 50 kb dérivées
d'un même ancêtre, avec leurs lectures ONT simulées. Les génomes sont versionnés
(ils servent d'attendu), les lectures non — elles se régénèrent à l'identique,
le tirage étant à graine fixe.

| Souche | Contenu |
|--------|---------|
| `souche_A` | souche de base |
| `souche_B` | 12 SNPs de A — cas épidémique, sous le seuil de transmission |
| `souche_C` | ~100 SNPs de A — souche non apparentée |
| `souche_D_fragmentee` | C privée d'une région de 12 kb — dénominateur réduit dans l'alignement « tous les SNPs » |
| `reference.fasta` | souche externe, pour `--reference_fasta` |

### Exécution de bout en bout

```bash
python3 tests/make_test_data.py        # génère les lectures (une seule fois)
nextflow run main.nf -profile test
```

Le profil `test` règle la taille de génome, le filtrage et le modèle Medaka pour
ces données. Il garde en revanche les chemins par défaut des bases Kraken2 et
CheckM2, qui ne peuvent pas être fournies avec le dépôt : sur une autre machine,
les passer en ligne de commande.

```bash
nextflow run main.nf -profile test --kraken_db /chemin/kraken2_db --checkm2_db /chemin/uniref100.KO.1.dmnd
```

### Tests unitaires

Ils couvrent les fonctions de `bin/phylo_report.py` — calcul des distances,
lecture des fichiers QC, génération des tableaux — et ne demandent ni Docker ni
base de données.

```bash
pip install biopython plotly pandas numpy pytest
python -m pytest tests/unit -v
```

L'intégration continue (`.github/workflows/ci.yml`) exécute à chaque poussée le
lint Nextflow, la résolution de tous les profils et ces tests unitaires. Elle ne
lance pas le pipeline complet, hors de portée d'un exécuteur GitHub Actions.

## Logiciels utilisés

| Outil | Version | Usage |
|-------|---------|-------|
| Chopper | 0.9.0 | Filtrage qualité des reads |
| NanoStat | 1.6.0 | Statistiques des reads |
| Kraken2 | 2.1.3 | Identification taxonomique |
| Bracken | 3.1 | Réestimation des abondances au rang espèce |
| Flye | 2.9.6 | Assemblage de novo |
| Medaka | 2.2.1 | Polissage des assemblages |
| Qualimap | 2.3 | QC du mapping BAM |
| QUAST | 5.2.0 | QC structurel des assemblages |
| MLST | 2.23.0 | Typage MLST |
| CheckM2 | 1.0.2 | Complétude et contamination |
| kSNP4 | 4.0 | SNP calling multi-souches |
| IQ-TREE2 | 2.4.0 | Arbre phylogénétique ML |
| MultiQC | 1.34 | Rapport QC agrégé |

> Ces versions sont déclarées une seule fois, dans le bloc `params.versions` de
> `nextflow.config`. Elles composent le tag de chaque image Docker **et**
> alimentent le pied de page du rapport : les deux ne peuvent pas diverger.
> Le tableau ci-dessus est une copie de lecture — en cas de doute, la
> configuration fait foi.

## Notes

- Une souche de référence déjà assemblée peut être ajoutée avec `--reference_fasta`. Elle apparaît dans l'arbre, la matrice SNP et le tableau MLST, avec « N/A » dans le tableau QC. Dans l'identification taxonomique, son espèce est affichée (Kraken2 sur ses contigs, espèce couvrant le plus de paires de bases) avec « N/A » dans les autres colonnes. Elle n'est pas comptée dans le nombre d'échantillons du rapport. Son nom ne doit pas être identique à celui d'un échantillon du run, et elle compte dans les seuils de 3 et 4 souches ci-dessous.
- Le pipeline requiert **au minimum 3 souches** pour produire un arbre phylogénétique, et **au minimum 4** pour le bootstrap (désactivé automatiquement en dessous).
- Le pipeline s'arrête si une souche n'a plus aucun read après filtrage.
- Le modèle Medaka doit correspondre à la flowcell et au mode de basecalling utilisés dans MinKNOW lors du séquençage.
- Les bases de données Kraken2 et CheckM2 sont stockées en dehors du pipeline et réutilisées entre les runs.
- Les assemblages NOK dans le rapport QC ne sont pas exclus automatiquement de la phylogénie — ils sont signalés pour information.

## Auteur

Nicolas Delettre — Hôpitaux Paris Saint-Joseph / Marie-Lannelongue