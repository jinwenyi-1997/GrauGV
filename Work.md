# GrauGV Genome Analysis Pipeline

## Overview

Pipeline for:

* Genome assembly
* ORF annotation
* Core gene phylogeny
* K2P analysis
* Promoter analysis
* Collinearity analysis
* SNP analysis

---

# 1. Genome Assembly

## 1.1 Estimate Sequencing Depth

```bash
seqkit stats ../rawdata/GrauGV_1.fq.gz ../rawdata/GrauGV_2.fq.gz
```

---

## 1.2 Subsample Reads

```bash
source ~/.bashrc
conda activate bbtools

reformat.sh \
    in1=../rawdata/GrauGV_1.fq.gz \
    in2=../rawdata/GrauGV_2.fq.gz \
    out1=sub_1.fq.gz \
    out2=sub_2.fq.gz \
    samplerate=0.021 \
    sampleseed=100

conda deactivate
```

---

## 1.3 Remove Host Reads

```bash
bowtie2-build host_Graphiphora_augur.fna host_index
```

```bash
nohup bowtie2 \
    -x host_index \
    -1 ../rawdata/GrauGV_1.fq.gz \
    -2 ../rawdata/GrauGV_2.fq.gz \
    --un-conc-gz clean_reads.fq.gz \
    -S host_aligned.sam \
    > bowtie2.log 2>&1 &
```

---

## 1.4 Assembly

```bash
source ~/.bashrc
conda activate bbtools

reformat.sh \
    in1=clean_reads.fq.1.gz \
    in2=clean_reads.fq.2.gz \
    out1=sub_1.fq.gz \
    out2=sub_2.fq.gz \
    samplerate=0.01 \
    sampleseed=100

conda deactivate
```

```bash
source ~/.bashrc
conda activate unicycler

unicycler \
    -1 sub_1.fq.gz \
    -2 sub_2.fq.gz \
    -o unicycler_clean

conda deactivate
```

Bandage inspection followed by Sanger validation.

Final genome:

```text
GrauGV.fasta
```

---

# 2. ORF Annotation and GFF Construction

## 2.1 Prepare Reference Database

```bash
cat ../../GV_reference_genome/reference_pro_ncbi.fasta \
    ../../npv/03.ncbi_blast/reference.faa \
    > gv_npv_reference.faa
```

---

## 2.2 BLAST Annotation

```bash
makeblastdb \
    -in orfFinder.fa \
    -parse_seqids \
    -dbtype prot \
    -out index/pu
```

```bash
blastp \
    -db index/pu \
    -query gv_npv_reference.faa \
    -outfmt 6 \
    -evalue 1e-5 \
    -max_target_seqs 5 \
    -qcov_hsp_perc 50.0 \
    > blastn1.result
```

```bash
sed 's/:/	/g' blastn1.result > blastn1_tab.result
```

```bash
awk -F'	' 'BEGIN{OFS="	"} {gsub("ORF","",$2); print}' \
    blastn1_tab.result \
    | sort -k2,2n \
    > blastn1_tab_sorted.result
```

Manual curation:

```text
blast_final_result_resort.txt
```

---

## 2.3 Rotate Genome

```bash
seqret \
    -sequence ../01.assemble/GrauGV.fasta \
    -sbegin 4929 \
    -osformat2 fasta \
    > GrauGV_rotated.fasta
```

---

## 2.4 Generate GFF3

```bash
chmod +x make_gff3_geneCDS.sh
./make_gff3_geneCDS.sh blast_final_result_resort.txt > GrauGV_V1.gff3
```

```bash
awk 'BEGIN{FS=OFS="	"} 
$4>$5 {tmp=$4; $4=$5; $5=tmp} 
{print}' GrauGV_V1.gff3 > GrauGV_fixed.gff3
```

```bash
gff3sort.pl --precise GrauGV_fixed.gff3 > GrauGV.sorted.gff3
```

---

## 2.5 make_gff3_geneCDS.sh

```bash
#!/bin/bash

echo "##gff-version 3"

while IFS=$'	' read -r geneid start end prot; do

    product=$(echo "$prot" | sed 's/.*\.1_//')

    if [ "$start" -lt "$end" ]; then
        strand="+"
    else
        strand="-"
    fi

    echo -e "GrauGV	blastp	gene	${start}	${end}	.	${strand}	.	ID=${geneid};Name=${geneid}"

    echo -e "GrauGV	blastp	CDS	${start}	${end}	.	${strand}	0	ID=CDS-${geneid};Parent=${geneid};product=${product}"

done < "$1"
```

---

# 3. Core Gene Phylogeny

## 3.1 Prepare Dataset

```bash
cat ~/jwy/2025MG/GV_reference_genome/core_gene_pro.fasta \
    ../GrauGV_protein.fasta \
    > reference_GrauGV.faa
```

```bash
grep -F -f helicase.list ../02.ncbi_blast/blastn1.result > blastn1.helicase.txt
```

---

## 3.2 Build Supergene

```bash
python build_supergene_part1_mafft.py
python build_supergene_part2_split.py
```

Trim alignment:

```bash
python supergene_trimmed.py
```

---

## 3.3 Phylogenetic Tree

```bash
iqtree \
    -s supergene_trimmed.fasta \
    -m LG+G \
    -bb 1000 \
    -nt AUTO
```

---

## 3.4 build_supergene_part1_mafft.py

```python
#!/usr/bin/env python3

import os
import subprocess
from collections import Counter

import pandas as pd
from Bio import SeqIO


gene_table = "core_gene.csv"
reference_fasta = "reference_GrauGV.faa"
output_dir = "aligned_genes"

os.makedirs(output_dir, exist_ok=True)


df = pd.read_csv(gene_table)
seq_dict = SeqIO.to_dict(SeqIO.parse(reference_fasta, "fasta"))

for gene in df.columns[3:]:

    records = []

    for _, row in df.iterrows():

        protein_id = row[gene]
        species = row['abbreviation']

        if pd.isna(protein_id):
            records.append((species, None))
        else:
            records.append((species, seq_dict.get(protein_id)))

    tmp_fasta = f"{output_dir}/{gene}.fa"

    with open(tmp_fasta, "w") as out_f:

        counter = Counter()

        for species, rec in records:

            counter[species] += 1
            idx = counter[species] - 1
            tmp_id = f"{species}_{gene}_{idx}"

            if rec is None:
                out_f.write(f">{tmp_id}
-
")
            else:
                out_f.write(f">{tmp_id}
{str(rec.seq)}
")

    aligned_file = f"{output_dir}/{gene}_aligned.fa"

    subprocess.run(
        ["mafft", "--auto", "--quiet", tmp_fasta],
        stdout=open(aligned_file, "w")
    )
```

---

## 3.5 build_supergene_part2_split.py

```python
#!/usr/bin/env python3

import os

import pandas as pd
from Bio import SeqIO


core_gene_csv = "core_gene.csv"
aligned_dir = "aligned_genes"
supergene_fasta = "supergene.fasta"


df = pd.read_csv(core_gene_csv)


gene_list = df.columns[3:]
species_list = df['abbreviation'].tolist()


aligned_gene_dict = {}

for gene in gene_list:

    aligned_file = os.path.join(
        aligned_dir,
        f"{gene}_aligned.fa"
    )

    if not os.path.exists(aligned_file):
        continue

    aligned_gene_dict[gene] = SeqIO.to_dict(
        SeqIO.parse(aligned_file, "fasta")
    )


with open(supergene_fasta, "w") as out_f:

    for species in species_list:

        concatenated_seq = ""

        for gene in gene_list:

            aligned_seqs = aligned_gene_dict.get(gene, {})

            matching = [
                rec for rec_id, rec in aligned_seqs.items()
                if rec_id.startswith(f"{species}_{gene}_")
            ]

            if matching:
                concatenated_seq += str(matching[0].seq)
            else:
                length = max(
                    (len(rec.seq) for rec in aligned_seqs.values()),
                    default=0
                )
                concatenated_seq += "-" * length

        out_f.write(f">{species}
{concatenated_seq}
")
```

---

# 4. K2P Distance Analysis

```bash
cat ncbi_k2p_pro.fasta ../GrauGV_protein.fasta > reference.fasta
```

```bash
> output.fasta

while read id; do
    seqkit grep -p "$id" reference.fasta >> output.fasta
done < temp.txt
```

---

# 5. Promoter Analysis

## 5.1 Extract Upstream Regions

```bash
grep 'product=GrauGV-' ../GrauGV.gff3 > new_gene_only.gff
```

```bash
seqkit subseq \
    --gtf new_gene_only.gff \
    ../GrauGV.fa \
    -u 180 \
    -o GrauGV_upstream180.fa
```

---

## 5.2 Motif Search

```bash
seqkit locate \
    -d \
    -i \
    -f 00.promoter.fa \
    GrauGV_upstream180.fa \
    > GrauGV.promoter
```

---

## 5.3 Protein Property Analysis

```bash
grep -o 'Name=[^;]*' new_gene_only.gff | cut -d= -f2 > novel_orf.list
```

```bash
seqkit grep \
    -f novel_orf.list \
    ../GrauGV_protein.fasta \
    -o novel_orf.pep.fa
```

```bash
pepstats \
    -sequence novel_orf.pep.fa \
    -outfile novel_orf.pepstats
```

---

# 6. Collinearity Analysis

## 6.1 Build BLAST Database

```bash
makeblastdb \
    -in ../GrauGV_protein.fasta \
    -parse_seqids \
    -dbtype prot \
    -out index/pu
```

---

## 6.2 Run BLAST Pipeline

```bash
bash blast-organize.sh
```

---

## 6.3 blast-organize.sh

```bash
#!/bin/bash

DB=index/pu
QUERY_DIR=reference_faa_gff

for faa in "$QUERY_DIR"/*.faa; do

    [ -e "$faa" ] || break

    base=$(basename "$faa" .faa)

    blastp \
        -db "$DB" \
        -query "$faa" \
        -outfmt 5 \
        -qcov_hsp_perc 50.0 \
        -out ${base}.blastp.xml

done


for fna in "$QUERY_DIR"/*.fna; do

    [ -e "$fna" ] || break

    base=$(basename "$fna" .fna)

    blastx \
        -db "$DB" \
        -query "$fna" \
        -outfmt 6 \
        -qcov_hsp_perc 50.0 \
        -out ${base}.blastx.xml

done
```

---

# 7. SNP Analysis

## 7.1 Read Mapping

```bash
samtools faidx ../GrauGV.fa
bwa index GrauGV.fa
```

```bash
bwa mem \
    -t 16 \
    GrauGV.fa \
    ../01.assemble/clean_reads.fq.1.gz \
    ../01.assemble/clean_reads.fq.2.gz \
    > sample.sam
```

```bash
samtools view -@ 16 -bS sample.sam > sample.bam
samtools sort -@ 16 sample.bam -o sample.sorted.bam
```

---

## 7.2 Variant Calling

```bash
freebayes \
    -f GrauGV.fa \
    --min-coverage 10 \
    --min-base-quality 20 \
    --min-mapping-quality 30 \
    sample.sorted.bam \
    > variants.vcf
```

```bash
bcftools view -v snps variants.vcf > variants.snp.vcf
```

```bash
bcftools filter \
    -i 'QUAL>30 && INFO/DP>10' \
    variants.snp.vcf \
    > variants.filtered.vcf
```

---

## 7.3 Variant Annotation

```bash
bcftools csq \
    -f GrauGV.fa \
    -g GrauGV.gff3 \
    variants.filtered.vcf.gz \
    -o variants.annotated.vcf
```

```bash
bcftools view \
    -i 'INFO/AB>0.15 && QUAL>1000 && INFO/DP>1000' \
    variants.vcf \
    > highconf.vcf
```

---

# Software
| Software  | Version |
|-----------|----------|
| seqkit    | v2.9.0 |
| bbtools   | not detected |
| unicycler | not detected |
| bowtie2   | 2.5.4 |
| bwa       | 0.7.17-r1188 |
| samtools  | 1.19.2 |
| bcftools  | 1.17 |
| freebayes | v1.3.1 |
| MAFFT     | v7.520 |
| IQ-TREE   | 2.2.3 |
| EMBOSS    | 6.6.0.0 |
| BioPython | 1.81 |
| pandas    | 2.0.3 |

---

# Suggested Repository Structure


