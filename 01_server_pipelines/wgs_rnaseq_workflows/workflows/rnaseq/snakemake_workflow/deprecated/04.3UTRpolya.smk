### Usage: Get the Bedgraph (.wig) format from bam, for 3' UTR polya estimation.
rule bam2Bedgraph:
    input:
        ibam = "02.STAR2pass/{sample}/{sample}_Aligned.sortedByCoord.out.bam",
        ilog = "02.STAR2pass/{sample}/{sample}_Log.final.out"
    output:
        owig = "02.STAR2pass/{sample}/{sample}_Aligned.sortedByCoord.out.bam.wig",
        ostat = "02.STAR2pass/{sample}/{sample}_Aligned.sortedByCoord.out.bam.wig.mapped_reads.txt"
    threads: 1
    shell:
        """
        bedtools genomecov -bga -split -trackline -ibam {input.ibam} > {output.owig}
        depth=`grep 'Uniquely mapped reads number' {input.ilog} | cut -f2`
        echo -e "{wildcards.sample}\t{output.owig}\t$depth" > {output.ostat}
        """

rule combinewig:
    input:
        wigstats = expand("02.STAR2pass/{sample}/{sample}_Aligned.sortedByCoord.out.bam.wig.mapped_reads.txt", sample=SAMPLES)
    output:
        allstats = "04.MP1/3UTRpolya/all.mapped_reads.txt"
    threads: 1
    shell:
        """
        cat {input.wigstats} > {output.allstats}
        """

### Usage: estimate 3'UTR polya using Dapars2 (https://github.com/3UTR/DaPars2/wiki). You need to convert the bam into Bedgraph file, and prepare config file first. (config file format: https://github.com/3UTR/DaPars2/wiki#step-3-run-dapars2-dapars2_multi_sample_multi_chrpy)
rule Dapars2_config:
    input:
        samplelist = SAMPLELIST,
        allstats = "04.MP1/3UTRpolya/all.mapped_reads.txt",
        threeUTRBED = THREEUTRBED
    output:
        stat = "04.MP1/3UTRpolya/{tissue}/{tissue}_mapped_reads.txt",
        config = "04.MP1/3UTRpolya/{tissue}/{tissue}.config"
    params:
        outdir = "04.MP1/3UTRpolya"
    threads: 4
    shell:
        """
        # generate sequencing depth file
        awk '$2=="{wildcards.tissue}"' {input.samplelist} | csvtk join -t -H -f '1;1' - {input.allstats} | cut -f3,4 > {output.stat}
        # generate config file
        wigs=`cut -f1 {output.stat} | tr '\\n' ',' | sed 's/,$/\\n/g'`
        echo -e "Annotated_3UTR={input.threeUTRBED}\\nAligned_Wig_files=$wigs\\nOutput_directory={params.outdir}/{wildcards.tissue}/{wildcards.tissue}\\nOutput_result_file={wildcards.tissue}\\nCoverage_threshold=10\\nNum_Threads={threads}\\nsequencing_depth_file={output.stat}" > {output.config}
        """

rule Dapars2:
    input:
        config = "04.MP1/3UTRpolya/{tissue}/{tissue}.config",
        dapars2DIR = DAPARS2DIR
    output:
        pdui = "04.MP1/3UTRpolya/{tissue}/{tissue}_{chrom}/{tissue}_result_temp.{chrom}.txt"
    params:
        outdir = "04.MP1/3UTRpolya"
    threads: 4
    shell:
        """
        # run Dapars2
        python {input.dapars2DIR}/src/Dapars2_Multi_Sample.py {input.config} {wildcards.chrom}
        """

