# Create environment

mamba create -n go_enrichment python=3.12
mamba activate go_enrichment

# Install required tools

mamba install -c bioconda bedtools samtools emboss

# Index reference genome

samtools faidx hg38.fa

# Generate chromosome size file

cut -f1,2 hg38.fa.fai > hg38.genome

# Convert annotation file into TSS BED format

zcat human_gene_annotation.tsv.gz | \
awk 'BEGIN{OFS="\t"}
NR>1{

    if($8==-1 || $8=="" || $7=="")
        next

    chrom="chr"$5

    if(chrom=="chrMT")
        chrom="chrM"

    tss=$8 + 0

    strand="+"

    if($6==-1)
        strand="-"

    print chrom,
          tss,
          tss+1,
          chrom"@"tss"-"(tss+1)"|"$7,
          ".",
          strand

}' > genes_tss_clean.bed

# Remove chromosomes absent from genome file

grep -Fwf <(cut -f1 hg38.genome) genes_tss_clean.bed \
> genes_tss_final.bed

# Generate strand-aware 500 bp promoter regions

bedtools slop \
-i genes_tss_final.bed \
-g hg38.genome \
-l 500 \
-r 0 \
-s \
> promoters_500bp.bed
