#!/bin/bash
set -euo pipefail

# Coverage jobs are launched after alignment/duplicate removal is finished.
mkdir -p Logs/mosdepth
for sample in `cat sample.list`
do
        sbatch -p "low" -N 1 -n 1 --mem-per-cpu=2G -J yunshang.wgs.mosdepth.${sample} \
		-o Logs/mosdepth/${sample}.log -e Logs/mosdepth/${sample}.log --exclude=comput1 \
		./mosdepth.sh $sample
done

for sample in `cat sample.list` ; do echo -e "$sample\t`grep -w 'total' 01.mapping/${sample}/${sample}.50k.mosdepth.summary.txt | awk '{print $4}'`" ; done > coverage.list
