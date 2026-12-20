### Usage: RNA-Seq SNP calling using gatk HaplotypeCaller to get the gvcf file per sample (prepare for the population joint calling).
rule HaplotypeCaller_pop:
    input:
        bam ="03.mkdup/{sample}/{sample}_bqsr.cram",
        ref = REFFA,
        dbSNP = DBSNP
    output:
        gvcf = "05.SNPcalling_pop/gvcf/{sample}/{sample}.g.vcf.gz"
    threads: 4
    shell:
        """
        gatk --java-options "-XX:ParallelGCThreads={threads}" HaplotypeCaller \
            --spark-runner LOCAL \
            --native-pair-hmm-threads {threads} \
            -ERC GVCF \
            -dbsnp {input.dbSNP} \
            -I {input.bam} -R {input.ref} -O {output.gvcf} \
            --dont-use-soft-clipped-bases true \
            --output-mode EMIT_ALL_CONFIDENT_SITES \
            --standard-min-confidence-threshold-for-calling 0
        """

### Usage: Combine and gvcfs together after the HaplotypeCaller GVCF mode, perform joint genotyping. To speed up, we could split the genome into blocks (such as 5MB windows) by interval option.
rule combinegvcf_pop:
    input:
        gvcfs=expand("05.SNPcalling_pop/gvcf/{sample}/{sample}.g.vcf.gz", sample=SAMPLES)
    output:
        map = "05.SNPcalling_pop/all.gvcf.map"
    threads: 1
    shell:
        """
        for gvcf in {input.gvcfs} ; do echo -e "`basename $gvcf .g.vcf.gz`\t$gvcf" ; done > {output.map}
        """

rule GenomicsDBImport_pop:
    input:
        gvcfs = expand("05.SNPcalling_pop/gvcf/{sample}/{sample}.g.vcf.gz", sample=SAMPLES),
        map = "05.SNPcalling_pop/all.gvcf.map",
        ref = REFFA
    output:
        json = "05.SNPcalling_pop/genomicsDB/{interval}/callset.json"
    params:
    	path = "05.SNPcalling_pop/genomicsDB/{interval}"
    threads: 4
    shell:
        """
        rm -rf {params.path}
        source activate gatk4
        gatk --java-options "-Xmx30g -XX:ParallelGCThreads={threads}" GenomicsDBImport \
            -R {input.ref} --sample-name-map {input.map} \
            --genomicsdb-workspace-path {params.path} \
            -L {wildcards.interval} --reader-threads {threads}
        """

rule GenotypeGVCFs_pop:
    input:
        json = "05.SNPcalling_pop/genomicsDB/{interval}/callset.json",
        ref = REFFA
    output:
        vcf = "05.SNPcalling_pop/genotype/{interval}.vcf.gz"
    params:
    	path = "05.SNPcalling_pop/genomicsDB/{interval}"
    threads: 4
    shell:
        """
        source activate gatk4
        gatk --java-options "-XX:ParallelGCThreads={threads}" GenotypeGVCFs \
            -R {input.ref} -V gendb://{params.path} -O {output.vcf}
        """

rule VariantFiltration_pop:
    input:
        ivcf = "05.SNPcalling_pop/genotype/{interval}.vcf.gz",
        ref = REFFA
    output:
        mvcf = temp("05.SNPcalling_pop/filter/{interval}.marked.vcf.gz"),
        fvcf = "05.SNPcalling_pop/filter/{interval}.filtered.vcf.gz"
    threads: 4
    shell:
        """
        # Step 8. Filter the snps to get the high quality ones
        gatk --java-options "-XX:ParallelGCThreads={threads}" VariantFiltration \
            -R {input.ref} -V {input.ivcf} -O {output.mvcf} \
            -window 35 -cluster 3 \
            --filter-name FS30 --filter-expression "FS>30.0" \
            --filter-name QD2 --filter-expression "QD<2.0"

        # Step 9. Selected variants
        gatk --java-options "-XX:ParallelGCThreads={threads}" SelectVariants \
            -R {input.ref} -V {output.mvcf} -O {output.fvcf} \
            --select-type-to-include SNP --exclude-filtered \
            --create-output-variant-index true
        """

### Usage: Concatenate or combine VCF/BCF files. All source files must have the same sample columns appearing in the same order.
rule vcfconcat_pop:
    input:
        ivcfs = expand("05.SNPcalling_pop/filter/{interval}.filtered.vcf.gz", interval=INTERVALS)
    output:
        filelist = "05.SNPcalling_pop/vcf/{chrom}.txt",
        ovcf = "05.SNPcalling_pop/vcf/{chrom}.vcf.gz"
    threads: 4
    shell:
        """
        ls -1v {input.ivcfs} | grep "{wildcards.chrom}:" > {output.filelist}
        bcftools concat -f {output.filelist} \
            -O z -o {output.ovcf} --threads {threads}
        bcftools index {output.ovcf} --threads {threads}
        """
