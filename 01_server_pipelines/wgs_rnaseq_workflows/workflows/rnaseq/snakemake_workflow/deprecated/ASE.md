# ASE

## mapping bias

```shell
rule wasp_star:
    input:
        wasppy = WASPPY,
        waspDIR = WASPDIR,
        gtf = GTFFILE,
        ibam = "02.STAR2pass/{sample}/{sample}_Aligned.sortedByCoord.out.bam",
        vcf = "06.recalINFO/chrAuto.filtered.vcf.gz",
        staridx = STARIDX
    output:
        ovcf = temp("07.WASP_STAR/{sample}/{sample}.vcf"),
        obam = "07.WASP_STAR/{sample}/{sample}_Aligned.sortedByCoord.out.bam",
        logout = "07.WASP_STAR/{sample}/{sample}_Log.final.out",
        fbam = "07.WASP_STAR/{sample}/{sample}_Aligned.sortedByCoord.out.filtered.bam",
        fdbam = temp("07.WASP_STAR/{sample}/{sample}_Aligned.sortedByCoord.out.filtered.rmdup.bam"),
        fdsbam = "07.WASP_STAR/{sample}/{sample}_Aligned.sortedByCoord.out.filtered.rmdup.sorted.bam",
    params:
        fqdir = "01.fastpQC",
        outdir = "07.WASP_STAR"
    threads: 4
    shell:
        """
        bcftools view 06.recalINFO/chrAuto.filtered.vcf.gz -s {wildcards.sample} --threads {threads} > {output.ovcf}
        if [ -f "{params.fqdir}/{wildcards.sample}/{wildcards.sample}_2.clean.fq.gz" ];then \
            # for pair-end reads
            STAR \
                --genomeDir {input.staridx} \
                --sjdbGTFfile {input.gtf} \
                --twopassMode Basic \
                --readFilesIn \
                    {params.fqdir}/{wildcards.sample}/{wildcards.sample}_1.clean.fq.gz \
                    {params.fqdir}/{wildcards.sample}/{wildcards.sample}_2.clean.fq.gz \
                --outFileNamePrefix {params.outdir}/{wildcards.sample}/{wildcards.sample}_ \
                --runThreadN {threads} \
                --readFilesCommand zcat \
                --outSAMtype BAM SortedByCoordinate \
                --outFilterMismatchNmax 3 \
                --outSAMunmapped Within \
                --chimSegmentMin 10 \
                --chimOutType Junctions \
                --chimOutJunctionFormat 1 \
                --outFilterType BySJout \
                --alignSJoverhangMin 8 \
                --alignSJDBoverhangMin 1 \
                --varVCFfile {output.ovcf} \
                --waspOutputMode SAMtag \
                --outSAMattributes NH HI AS nM NM ch vA vG vW \
                --outSAMattrRGline ID:{wildcards.sample} SM:{wildcards.sample}
            # Filter out multi-mapping reads and reads that do not pass WASP filtering
            samtools view -h -q 255 {output.obam} | grep "vW:i:1\|^@" | samtools view -b > {output.fbam}
            # Filter duplicate reads
            {input.wasppy} {input.waspDIR}/mapping/rmdup_pe.py \
                {output.fbam} {output.fdbam}
            samtools sort -o {output.fdsbam} --threads {threads} {output.fdbam}
            samtools index {output.fdsbam} -@ {threads}
        else
        # for single-end reads
        	STAR \
                --genomeDir {input.staridx} \
                --sjdbGTFfile {input.gtf} \
                --twopassMode Basic \
                --readFilesIn \
                    {params.fqdir}/{wildcards.sample}/{wildcards.sample}.clean.fq.gz \
                --outFileNamePrefix {params.outdir}/{wildcards.sample}/{wildcards.sample}_ \
                --runThreadN {threads} \
                --readFilesCommand zcat \
                --outSAMtype BAM SortedByCoordinate \
                --outFilterMismatchNmax 3 \
                --outSAMunmapped Within \
                --chimSegmentMin 10 \
                --chimOutType Junctions \
                --chimOutJunctionFormat 1 \
                --outFilterType BySJout \
                --alignSJoverhangMin 8 \
                --alignSJDBoverhangMin 1 \
                --varVCFfile {output.ovcf} \
                --waspOutputMode SAMtag \
                --outSAMattributes NH HI AS nM NM ch vA vG vW \
                --outSAMattrRGline ID:{wildcards.sample} SM:{wildcards.sample}
            # Filter out multi-mapping reads and reads that do not pass WASP filtering
            samtools view -h -q 255 {output.obam} | grep "vW:i:1\|^@" | samtools view -b > {output.fbam}
            # Filter duplicate reads
            {input.wasppy} {input.waspDIR}/mapping/rmdup.py \
                {output.fbam} {output.fdbam}
            samtools sort -o {output.fdsbam} --threads {threads} {output.fdbam}
            samtools index {output.fdsbam} -@ {threads}
        fi
        """
        
```

## 准备bed文件

```shell
awk ' $3 =="gene" {gsub("\"","",$10);OFS="\t";print $1,int($4)-1,$5,$10}' sheep.gtf > sheep.gene.bed
sed -i "s/;//g" sheep.gene.bed 
```

## run ASE

```shell
rule phaASEcount:
    input:
        phaser = PHASERDIR,
        vcf = "06.recalINFO/VCF/{sample}.filtered.vcf.gz",
        bam = "07.WASP_STAR/{sample}/{sample}_Aligned.sortedByCoord.out.filtered.rmdup.sorted.bam"
    output:
        ASE = "08_ASE_phaser/{sample}/{sample}"
    threads: 4
    params:
        fqdir = "01.fastpQC",
        sm = "{sample}"
    shell:
        """
        source <CLUSTER_HOME>/anaconda3/envs/phaser/bin/activate phaser
        if [ -f "{params.fqdir}/{wildcards.sample}/{wildcards.sample}_2.clean.fq.gz" ];then \
            <CLUSTER_HOME>/anaconda3/envs/phaser/bin/python2 {input.phaser}/phaser/phaser.py \
            --vcf {input.vcf} \
            --bam {input.bam} \
            --paired_end 1 \
            --mapq 255 \
            --baseq 10 \
            --sample {params.sm} \
            --threads {threads} \
            --o {output.ASE} \
            --output_read_ids 0 \
            --gw_phase_vcf 1 \
            --pass_only 0
        else
            <CLUSTER_HOME>/anaconda3/envs/phaser/bin/python2 {input.phaser}/phaser/phaser.py \
            --vcf {input.vcf} \
            --bam {input.bam} \
            --paired_end 0 \
            --mapq 255 \
            --baseq 10 \
            --sample 20 \
            --threads {threads} \
            --o {output.ASE} \
            --output_read_ids 0 \
            --gw_phase_vcf 1 \
            --pass_only 0
        fi
        """
rule phASER_gene:
    input:
        ha_counts = "08_ASE_phaser/{sample}/{sample}.haplotypic_counts.txt",
        generef = GENEBED
    output:
        AE = "08_ASE_phaser/{sample}/{sample}_phaser.gene_ae.txt"
    threads: 4
    params:
        path = "<CLUSTER_HOME>/software/phaser/",
        sm = "{sample}"
    shell:
        """
        python2 {params.path}/phaser_gene_ae/phaser_gene_ae.py \
        --haplotypic_counts {input.ha_counts} \
        --features {input.generef} \
        --o {output.AE}
        """
```

