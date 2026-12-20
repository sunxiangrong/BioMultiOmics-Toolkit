### Usage: RNA-Seq SNP calling using gatk HaplotypeCaller to get the gvcf file per sample (prepare for the population joint calling).
rule HaplotypeCaller_ind:
    input:
        bam ="03.mkdup/{sample}/{sample}_bqsr.cram",
        ref = REFFA,
        dbSNP = DBSNP
    output:
        vcf = "05.SNPcalling_ind/{sample}/{sample}.vcf.gz"
    threads: 4
    shell:
        """
        gatk --java-options "-XX:ParallelGCThreads={threads}" HaplotypeCaller \
            --spark-runner LOCAL \
            --native-pair-hmm-threads {threads} \
            -dbsnp {input.dbSNP} \
            -I {input.bam} -R {input.ref} -O {output.vcf} \
            --dont-use-soft-clipped-bases true \
            --output-mode EMIT_ALL_CONFIDENT_SITES \
            --standard-min-confidence-threshold-for-calling 0
        """

rule VariantFiltration_ind:
    input:
        ivcf = "05.SNPcalling_ind/{sample}/{sample}.vcf.gz",
        ref = REFFA
    output:
        mvcf = temp("05.SNPcalling_ind/{sample}/{sample}.marked.vcf.gz"),
        fvcf = "05.SNPcalling_ind/{sample}/{sample}.filtered.vcf.gz"
    threads: 4
    shell:
        """
        # Step 8. Filter the snps to get the high quality ones
        gatk --java-options "-XX:ParallelGCThreads={threads}" VariantFiltration \
            -R {input.ref} -V {input.ivcf} -O {output.mvcf} \
            -window 35 -cluster 3 \
            --filter-name FS30 --filter-expression "FS>30.0" \
            --filter-name QD2 --filter-expression "QD<2.0" \
            --filter-name DP5 --filter-expression "DP<5.0"

        # Step 9. Selected variants
        gatk --java-options "-XX:ParallelGCThreads={threads}" SelectVariants \
            -R {input.ref} -V {output.mvcf} -O {output.fvcf} \
            --select-type-to-include SNP --exclude-filtered \
            --create-output-variant-index true
        """
