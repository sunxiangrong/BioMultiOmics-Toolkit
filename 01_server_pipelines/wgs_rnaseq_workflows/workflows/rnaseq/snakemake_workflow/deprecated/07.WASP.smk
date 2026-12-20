### Pipeline for mappability filtering using STAR (https://github.com/broadinstitute/gtex-pipeline/blob/master/rnaseq/src/run_STAR.py) (https://github.com/broadinstitute/gtex-pipeline/tree/master/qtl/leafcutter#2-generating-exon-exon-junction-counts-with-regtools) and WASP (https://github.com/bmvdgeijn/WASP/tree/master/mapping)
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

### Pipeline for mappability filtering (https://github.com/bmvdgeijn/WASP/tree/master/mapping)
## Step 1: Create HDF5 SNP files.
rule wasp_vcf2h5:
    input:
        ref = REFFA,
        vcfs = expand("06.recalINFO/{chrom}.filtered.vcf.gz", chrom=CHROMS)
    output:
        hap = "07.WASP/haplotypes.h5",
        idx = "07.WASP/snp_index.h5",
        tab = "07.WASP/snp_tab.h5"
    threads: 1
    shell:
        """
        snp2h5 --chrom {input.ref}.fai \
            --format vcf \
            --haplotype {output.hap} \
            --snp_index {output.idx} \
            --snp_tab {output.tab} \
            {input.vcfs}
        """

## Step 2: Map the fastq files (DONE in 02.STAR2pass)
## Step 3: Identify reads that may have mapping biases. We need the python of WASP environment. WARNING: the output file is SAM format but not BAM format! It's better to change the output mode into 'wb' in line 139-142 in find_intersecting_snps.py.
## Step 4: Map the PREFIX.remap.fq.gz using the same mapping arguments used in Step 2. Note that the arguments should be exactly the same as those in Step 2 EXCEPT for arguments that directly modify the reads that are used by the aligner. For example the direct read trimming arguments should be used in Step 2 ONLY.
rule wasp_find_intersecting_snps:
    input:
        wasppy = WASPPY,
        waspDIR = WASPDIR,
        hap = "07.WASP/haplotypes.h5",
        idx = "07.WASP/snp_index.h5",
        tab = "07.WASP/snp_tab.h5",
        ibam = "02.STAR2pass/{sample}/{sample}_Aligned.sortedByCoord.out.bam",
        gtf = GTFFILE,
        staridx = STARIDX
    output:
        keepbam = temp("07.WASP/{sample}/{sample}_Aligned.sortedByCoord.out.keep.bam"),
        toremapbam = temp("07.WASP/{sample}/{sample}_Aligned.sortedByCoord.out.to.remap.bam"),
        starbam = temp("07.WASP/{sample}/{sample}_reAligned.sortedByCoord.out.bam"),
        starbai = "07.WASP/{sample}/{sample}_reAligned.sortedByCoord.out.bam.bai",
        logout = "07.WASP/{sample}/{sample}_reLog.final.out"
    params:
        fqdir = "01.fastpQC",
        outdir = "07.WASP"
    threads: 4
    shell:
        """
        if [ -f "{params.fqdir}/{wildcards.sample}/{wildcards.sample}_2.clean.fq.gz" ];then \
            # Step 3 for pair-end reads
            {input.wasppy} {input.waspDIR}/mapping/find_intersecting_snps.py \
                --is_paired_end --is_sorted \
                --output_dir {params.outdir}/{wildcards.sample} \
                --snp_tab {input.tab} \
                --snp_index {input.idx} \
                --haplotype {input.hap} \
                {input.ibam}
            # Step 4 for pair-end reads
            STAR \
                --genomeDir {input.staridx} \
                --sjdbGTFfile {input.gtf} \
                --twopassMode Basic \
                --readFilesIn \
                    {params.outdir}/{wildcards.sample}/{wildcards.sample}_Aligned.sortedByCoord.out.remap.fq1.gz \
                    {params.outdir}/{wildcards.sample}/{wildcards.sample}_Aligned.sortedByCoord.out.remap.fq2.gz \
                --outFileNamePrefix {params.outdir}/{wildcards.sample}/{wildcards.sample}_re \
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
                --alignSJDBoverhangMin 1
            samtools index {output.starbam} -@ {threads}
        else
            # Step 3 for single-end reads
            {input.wasppy} {input.waspDIR}/mapping/find_intersecting_snps.py \
                --is_sorted \
                --output_dir {params.outdir}/{wildcards.sample} \
                --snp_tab {input.tab} \
                --snp_index {input.idx} \
                --haplotype {input.hap} \
                {input.ibam}
            # Step 4 for single-end reads
            STAR \
                --genomeDir {input.staridx} \
                --sjdbGTFfile {input.gtf} \
                --twopassMode Basic \
                --readFilesIn \
                    {params.outdir}/{wildcards.sample}/{wildcards.sample}_Aligned.sortedByCoord.out.remap.fq.gz \
                --outFileNamePrefix {params.outdir}/{wildcards.sample}/{wildcards.sample}_re \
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
                --alignSJDBoverhangMin 1
            samtools index {output.starbam} -@ {threads}
        fi
        """

## Step 5: Use filter_remapped_reads.py to filter out reads where one or more of the allelic versions of the reads fail to map back to the same location as the original read.
## Step 6: Merge ${SAMPLE_NAME}*.keep.bam can be merged for a complete set of mappability-filtered aligned reads. The merged file should then be sorted and indexed.
rule wasp_filter_remapped_reads:
    input:
        wasppy = WASPPY,
        waspDIR = WASPDIR,
        toremapbam = "07.WASP/{sample}/{sample}_Aligned.sortedByCoord.out.to.remap.bam",
        starbam = "07.WASP/{sample}/{sample}_reAligned.sortedByCoord.out.bam",
        keepbam1 = "07.WASP/{sample}/{sample}_Aligned.sortedByCoord.out.keep.bam"
    output:
        keepbam2 = temp("07.WASP/{sample}/{sample}.keep.bam"),
        keepmgbam = temp("07.WASP/{sample}/{sample}.keep.merged.bam"),
        keepmgstbam = temp("07.WASP/{sample}/{sample}.keep.merged.sorted.bam")
    threads: 4
    shell:
        """
        # Step 5
        {input.wasppy} {input.waspDIR}/mapping/filter_remapped_reads.py \
            {input.toremapbam} {input.starbam} {output.keepbam2}
        # Step 6
        samtools merge -f -o {output.keepmgbam} --threads {threads} \
            {input.keepbam1} {output.keepbam2}
        samtools view -bq 255 {output.keepmgbam} --threads {threads} | \
        samtools sort -o {output.keepmgstbam} --threads {threads} -
        """

## Step 7: Filter duplicate reads. Programs such as samtools rmdup introduce bias when they filter duplicate reads because they retain the read with the highest score (which usually matches the reference). The script rmdup.py which performs unbiased removal of duplicate reads. The script discards duplicate reads at random (independent of their score). The input BAM or SAM file must be sorted.
rule wasp_rmdup:
    input:
        wasppy = WASPPY,
        waspDIR = WASPDIR,
        ibam = "07.WASP/{sample}/{sample}.keep.merged.sorted.bam"
    output:
        obam = temp("07.WASP/{sample}/{sample}.keep.merged.sorted.rmdup.bam"),
        osbam = "07.WASP/{sample}/{sample}.keep.merged.sorted.rmdup_sorted.bam",
        osbai = "07.WASP/{sample}/{sample}.keep.merged.sorted.rmdup_sorted.bam.bai"
    threads: 4
    params:
        fqdir = "01.fastpQC"
    shell:
        """
        if [ -f "{params.fqdir}/{wildcards.sample}/{wildcards.sample}_2.clean.fq.gz" ];then \
            {input.wasppy} {input.waspDIR}/mapping/rmdup_pe.py \
                {input.ibam} {output.obam}
        else
            {input.wasppy} {input.waspDIR}/mapping/rmdup.py \
                {input.ibam} {output.obam}
        fi
        samtools sort -o {output.osbam} --threads {threads} {output.obam}
        samtools index {output.osbam}
        """
