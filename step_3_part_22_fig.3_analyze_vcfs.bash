#!/bin/bash

# Total SNVs
for CEMT_VCF in /projects/epigenomics3/epigenomics3_results/users/ahauduc/arp/project/modules/1/output/H3K4me3/CEMT_{155,173,174,175,176,177,181,185,192,196,200}/wgs/*recal_hard_filtered_phased_snvs.vcf.gz
do
    echo "total_snvs $(basename $CEMT_VCF | awk -F '.' '{print $1}') $(bcftools view -v snps $CEMT_VCF | grep -v "^#" | wc -l)" | tr " " "\t"
done

# Unique positions
for CEMT_VCF in /projects/epigenomics3/epigenomics3_results/users/ahauduc/arp/project/modules/1/output/H3K4me3/CEMT_{155,173,174,175,176,177,181,185,192,196,200}/wgs/*recal_hard_filtered_phased_snvs.vcf.gz
do
    echo "unique_positions $(basename $CEMT_VCF | awk -F '.' '{print $1}') $(bcftools view -v snps $CEMT_VCF | grep -v "^#" | cut -f2 | sort -u | wc -l)" | tr " " "\t"
done

# Intersections of SNVs for all combinations of VCFs with one another
for CEMT_VCF in /projects/epigenomics3/epigenomics3_results/users/ahauduc/arp/project/modules/1/output/H3K4me3/CEMT_{155,173,174,175,176,177,181,185,192,196,200}/wgs/*recal_hard_filtered_phased_snvs.vcf.gz
do
    for CEMT_VCF2 in /projects/epigenomics3/epigenomics3_results/users/ahauduc/arp/project/modules/1/output/H3K4me3/CEMT_{155,173,174,175,176,177,181,185,192,196,200}/wgs/*recal_hard_filtered_phased_snvs.vcf.gz
    do
        echo "intersections $(basename $CEMT_VCF | awk -F '.' '{print $1}') $(basename $CEMT_VCF2 | awk -F '.' '{print $1}') $(bedtools intersect -u -a $CEMT_VCF -b $CEMT_VCF2 | wc -l)" | tr " " "\t"
    done
done

# Intersections of SNVs for all combinations of VCFs with one another, WHERE ALTERNATE ALLELE IS THE SAME
for CEMT_VCF in /projects/epigenomics3/epigenomics3_results/users/ahauduc/arp/project/modules/1/output/H3K4me3/CEMT_{155,173,174,175,176,177,181,185,192,196,200}/wgs/*recal_hard_filtered_phased_snvs.vcf.gz
do
    for CEMT_VCF2 in /projects/epigenomics3/epigenomics3_results/users/ahauduc/arp/project/modules/1/output/H3K4me3/CEMT_{155,173,174,175,176,177,181,185,192,196,200}/wgs/*recal_hard_filtered_phased_snvs.vcf.gz
    do
        # Overall and unique SNVs in each VCF
        echo "intersection_$(basename $CEMT_VCF | awk -F '.' '{print $1}')_in_$(basename $CEMT_VCF2 | awk -F '.' '{print $1}') $(bedtools intersect -a $CEMT_VCF -b $CEMT_VCF2 -wo | awk '{OFS='\t'} $5==$15' | wc -l) total_snvs_$(basename $CEMT_VCF | awk -F '.' '{print $1}') $(zcat $CEMT_VCF | grep -v "^#" | wc -l)" | tr " " "\t"
    done
done

# Jaccard and formatting into R-input-friendly format in one line
for CEMT_VCF in /projects/epigenomics3/epigenomics3_results/users/ahauduc/arp/project/modules/1/output/H3K4me3/CEMT_{155,173,174,175,176,177,181,185,192,196,200}/wgs/*recal_hard_filtered_phased_snvs.vcf.gz
do
    for CEMT_VCF2 in /projects/epigenomics3/epigenomics3_results/users/ahauduc/arp/project/modules/1/output/H3K4me3/CEMT_{155,173,174,175,176,177,181,185,192,196,200}/wgs/*recal_hard_filtered_phased_snvs.vcf.gz
    do
        echo "jaccard_$(basename $CEMT_VCF | \
        awk -F '.' '{print $1}')_$(basename $CEMT_VCF2 | \
        awk -F '.' '{print $1}')_$(bedtools jaccard -a $CEMT_VCF -b $CEMT_VCF2 -g /projects/epigenomics3/epigenomics3_results/users/ahauduc/arp/refs/chrom_info/hg38_no_alt.chromsizes.txt | tr "-" "_" | sed "s/\bjaccard\b//g" | tr -s '\t' | tr "\n" "\t")"
    done
done



