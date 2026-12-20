### Usage: Quantify the transposable elements expression on instance level. To do the analysis, we gonna use salmon software to build a instance-specific index. The steps are from the paper https://doi.org/10.1093/bib/bbab417. We will use the method in the paper beside, we need download the align file from repeatmask website https://www.repeatmasker.org/genomicDatasets/RMGenomicDatasets.html search for the organism and click the figure to download the file. If no appropriate data, we need generate the files using RepeatMasker (add -a option) (http://repeatmasker.org) first.
rule TE_quant:
    input:
        html = "01.fastpQC/{sample}/{sample}.html",
        json = "01.fastpQC/{sample}/{sample}.json",
        salmonrpidx = SALMONRPIDX
    output:
        sf = "04.MP1/repeat/{sample}/quant.sf",
        json = "04.MP1/repeat/{sample}/lib_format_counts.json"
    params:
        indir = "01.fastpQC",
        outdir = "04.MP1/repeat"
    threads: 4
    shell:
        """
        if [ -f "{params.indir}/{wildcards.sample}/{wildcards.sample}_2.clean.fq.gz" ];then 
            salmon quant \
                -i {input.salmonrpidx} \
                -l A \
                -1 {params.indir}/{wildcards.sample}/{wildcards.sample}_1.clean.fq.gz \
                -2 {params.indir}/{wildcards.sample}/{wildcards.sample}_2.clean.fq.gz \
                -p {threads} \
                -o {params.outdir}/{wildcards.sample}
        else
            salmon quant \
                -i {input.salmonrpidx} \
                -l A \
                -r {params.indir}/{wildcards.sample}/{wildcards.sample}.clean.fq.gz \
                -p {threads} \
                -o {params.outdir}/{wildcards.sample}
        fi
        """