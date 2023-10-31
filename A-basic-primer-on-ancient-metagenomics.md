## Session 1
### Introduction
In this tutorial, you will have a taste of how to analyze ancient metagenomes by exploring the data from [Early Divergent Strains of Yersinia pestis in Eurasia 5,000 Years Ago](https://www.cell.com/fulltext/S0092-8674(15)01322-7). In this study, the authors analyzed human remains dating from 2,800 to 5,000 years ago and by identifying *Yersinia pestis* showed that the plague infection was endemic in the human populations of Eurasia at least 3,000 years before any historical recordings of pandemics. From their summary:


> The bacteria Yersinia pestis is the etiological agent of plague and has caused human pandemics with millions of deaths in historic times. How and when it originated remains contentious. Here, we report the oldest direct evidence of Yersinia pestis identified by ancient DNA in human teeth from Asia and Europe dating from 2,800 to 5,000 years ago. By sequencing the genomes, we find that these ancient plague strains are basal to all known Yersinia pestis. We find the origins of the Yersinia pestis lineage to be at least two times older than previous estimates. We also identify a temporal sequence of genetic changes that lead to increased virulence and the emergence of the bubonic plague. Our results show that plague infection was endemic in the human populations of Eurasia at least 3,000 years before any historical recordings of pandemics.


We will reproduce some of the main analyses using the new tools we have been developing. After this tutorial, you will be able to:

- Map ancient metagenomic reads to a database of reference genomes to have an overview of the composition of the sample
- Identify the presence of a specific genomes in the ancient metagenome
- Authenticate the genome based on its damage patterns

> Note: We will skip some of the steps as they are quite computationally expensive.

### Preparing the stage
First let's create a folder where to work on your favorite location in the VM:

```bash
mkdir -p ~/ebame8-adna/
cd ~/ebame8-adna
```

And then we will download the following files into the VM:

```bash
wget --no-cache --no-cookies https://raw.githubusercontent.com/genomewalker/ebame8/main/ebame8-aDNA-tutorial/install.sh
wget --no-cache --no-cookies https://raw.githubusercontent.com/genomewalker/ebame8/main/ebame8-aDNA-tutorial/install-metaDMG.sh
```

and run:

```bash
bash install.sh
```

And once the conda environments are ready, we will install [metaDMG](https://www.biorxiv.org/content/10.1101/2022.12.06.519264v1.full)

```bash
conda activate metaDMG
bash install-metaDMG.sh
conda deactivate
```

Let's get some basic data and extract it:

```bash
wget http://files.metagenomics.eu/ebame8/data.tar
tar xvf data.tar
```


<br/>
<details>
  <summary>Expand to see all files that will be created</summary>
<div class="highlight highlight-source-shell notranslate position-relative overflow-auto" dir="auto">
<pre>
wget http://files.metagenomics.eu/ebame8/results/PRI-TJPGK-CATN-160-162.csv.gz
wget http://files.metagenomics.eu/ebame8/results/PRI-TJPGK-CATN-160-162.extended.derep.fq.gz
wget http://files.metagenomics.eu/ebame8/results/PRI-TJPGK-CATN-160-162.extended.fq.gz
wget http://files.metagenomics.eu/ebame8/results/PRI-TJPGK-CATN-160-162.filtered.bam
wget http://files.metagenomics.eu/ebame8/results/PRI-TJPGK-CATN-160-162_group-abundances-agg.tsv.gz
wget http://files.metagenomics.eu/ebame8/results/PRI-TJPGK-CATN-160-162.mapping.fastq.gz
wget http://files.metagenomics.eu/ebame8/results/PRI-TJPGK-CATN-160-162_no-multimap.tsv.gz
wget http://files.metagenomics.eu/ebame8/results/PRI-TJPGK-CATN-160-162.search.tsv
wget http://files.metagenomics.eu/ebame8/results/PRI-TJPGK-CATN-160-162.sorted.bam
wget http://files.metagenomics.eu/ebame8/results/PRI-TJPGK-CATN-160-162.sorted.rmdup.bam
wget http://files.metagenomics.eu/ebame8/results/PRI-TJPGK-CATN-160-162.sorted.rmdup.bam.bai
wget http://files.metagenomics.eu/ebame8/results/PRI-TJPGK-CATN-160-162.stats-filtered.tsv.gz
wget http://files.metagenomics.eu/ebame8/results/PRI-TJPGK-CATN-160-162.stats.tsv.gz
<pre>
</div>
</details>


### Mapping reads to a database of reference genomes

Most of the times, in ancient metagenomics we deal with datasets with a large number of reads. For example, the original dataset after from the paper after QC has ~1 billion reads. 

| file                   | format | type | num_seqs    | sum_len        | min_len | avg_len | max_len | Q1   | Q2   | Q3   | sum_gap | N50  | Q20(%) | Q30(%) | GC(%) |
| :--------------------- | :----- | :--- | :---------- | :------------- | :------ | :------ | :------ | :--- | :--- | :--- | :------ | :--- | :----- | :----- | :---- |
| RISE505_MA873_L1.fq.gz | FASTQ  | DNA  | 983,101,129 | 47,168,192,872 | 30      | 48.0    | 101     | 35.0 | 40.0 | 53.0 | 0       | 47   | 97.44  | 94.68  | 44.39 |


In this tutorial, we will use a slightly smaller fastq file with ~5 millions reads:

| file                         | format | type | num_seqs | sum_len   | min_len | avg_len | max_len | Q1   | Q2   | Q3   | sum_gap | N50  | Q20(%) | Q30(%) | GC(%) |
| :--------------------------- | :----- | :--- | :------- | :-------- | :------ | :------ | :------ | :--- | :--- | :--- | :------ | :--- | :----- | :----- | :---- |
| PRI-TJPGK-CATN-160-162.fq.gz | FASTQ  | DNA  | 5029981  | 259132601 | 30      | 51.5    | 101     | 36.0 | 45.0 | 69.0 | 0       | 56   | 96.76  | 94.06  | 53.51 |



## Extension, dereplication and mapping

Our approach for analysing ancient microbial data is a bit different from what is the norm in the field. After QC'ing our sequences we follow the following steps:

```
extension -> dereplication -> mapping -> filtering -> damage estimation
```

Let's activate the conda environment that we need:

```bash
conda activate mapping
```

One of the first steps we do is to extend the reads by doing very gentle assemblies, but before proceeding let's get some statistics for our fastQ files:

```bash
seqkit stats -j 5 -T data/fastq/PRI-TJPGK-CATN-160-162.fq.gz | csvtk -t pretty
```

> ℹ️ seqkit, csvtk and taxonkit are very useful tools. Check them at https://bioinf.shenwei.me/

And extend the reads using bbmap. We will need to do two different steps, first calculate how much [memory](https://jgi.doe.gov/data-and-tools/software-tools/bbtools/bb-tools-user-guide/bbnorm-guide/) we need so the extension is deterministic and then do the extension using the estimates:


```bash
MEM=$(loglog.sh seed=1234 k=17 in=data/fastq/PRI-TJPGK-CATN-160-162.fq.gz ignorebadquality 2> >(grep Cardinality) \
    | awk -vP=0.5 -vB=16 -vH=3 '{{print int( (((B*H)/8)*$2)/P )}}')

tadpole.sh -Xmx10G \
    k=17 \
    in=data/fastq/PRI-TJPGK-CATN-160-162.fq.gz \
    out=PRI-TJPGK-CATN-160-162.extended.fq.gz \
    mode=extend \
    ibb=f \
    prefilter=0 \
    el=100 er=100 \
    threads=16 \
    overwrite=true \
    trimends=9 \
    ecc=f ecco=f \
    filtermem="${MEM}" \
    conservative=t \
    ignorebadquality 
```

> Get the stats of PRI-TJPGK-CATN-160-162.extended.fq.gz

Once the reads have been extended, we will dereplicate them:

```bash 
seqkit rmdup -j 16 -s -o PRI-TJPGK-CATN-160-162.extended.derep.fq.gz PRI-TJPGK-CATN-160-162.extended.fq.gz
```
> Get the stats of PRI-TJPGK-CATN-160-162.extended.derep.fq.gz

Before mapping, we will get the original reads using the extended-dereplicated as a guide. Although we could use this set of reads for mapping, at the moment we prefer not to (any ideas why?):

```bash
filterbyname.sh in=data/fastq/PRI-TJPGK-CATN-160-162.fq.gz out=PRI-TJPGK-CATN-160-162.mapping.fastq.gz names=PRI-TJPGK-CATN-160-162.extended.derep.fq.gz threads=16 overwrite=t include=t
```

So finally we have the reads we can use for mapping. Although, we use Bowtie2, we follow a slightly different strategy for mapping:

```bash
bowtie2 -p 8 -k 100 -D 10 -R 2 \
    -N 0 -D 5 -R 1 -L 22 -i S,0,2.50 \
    --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.1" \
    -x data/mapping/db/aegenomics.db \
    -q PRI-TJPGK-CATN-160-162.mapping.fastq.gz --no-unal \
    | samtools view -F 4 -b > PRI-TJPGK-CATN-160-162.bam
    samtools sort -@ 2 -m 4G -o PRI-TJPGK-CATN-160-162.sorted.bam PRI-TJPGK-CATN-160-162.bam
```

The mapping will take some time, download the results from here: 
```bash
wget http://files.metagenomics.eu/ebame8/results/PRI-TJPGK-CATN-160-162.sorted.bam
```
<br/>
<details>
  <summary>Expand for an explanation of the parameters</summary>
<div class="highlight highlight-source-shell notranslate position-relative overflow-auto" dir="auto">
<pre>
There's a lot going on in this last command. First, with <b>-k</b> we ask for 100 alignments per read. This is because many of those reads are going to be mapping equally well to multiple references. We can adjust the % identity in <b>--score-min "L,0,-0.1"</b>, where the -0.1 == 90, 0.05 == 95%
We will do a fast search by using <b>-N 1 -D 5 -R 1 -L 22 -i S,0,2.50</b>. Those are the preset parameters for a fast search in Bowtie2, but with the difference that we are using <b>-N 1</b> to allow a mismatch in the seed to increase sensitivity and we will use.

The part <b>-i S,0,2.5</b> sets the interval function f to f(x) = 1 + 2.5 * sqrt(x), where x is the read length. It means how many seed substrings will generate.

This is just an example for the tutorial, in real life you might want to use:

recommended, good compromise between sensitivity, specificity and speed: <b>-D 15 -R 2 -N 1 -L 22 -i S,1,1.15 --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.1"</b>

faster: <b>-D 10 -R 2 -N 1 -L 22 -i S,0,2.50 --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.1"</b>

more sensitive, but ~10X slower: <b>-D 15 -R 2 -N 1 -L 20 -i S,1,1.15  --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.1"</b>

super sensitive, but ~20X slower (Reduce -L if you want to be more sensitive): <b>-D 15 -R 3 -N 1 -L 20 -i S,1,0.5  --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.1"</b>

</pre>
</div>
</details>

<br />


Now we have the reads mapped and ready for the next step!


## Filtering

Now is time to remove some noise. As we set `-k 100` for the mapping step, we will have lots of unspecific mappings. Also we will have references with uneven coverage or that the reads are clumped in a few regions. 


First we will remove duplicates from the BAM files:

And we will use sambamba to remove duplicates. Sambamba has similar heuristics than Picard, but is way faster:

```bash
sambamba markdup -r -t 16 -p PRI-TJPGK-CATN-160-162.sorted.bam PRI-TJPGK-CATN-160-162.sorted.rmdup.bam
```

And then, we will filter our the noise:

```
filterBAM --chunk-size 5 \
  --bam PRI-TJPGK-CATN-160-162.sorted.rmdup.bam \
  -N \
  -r data/mapping/misc/aegenomics.db.len.map \
  -A 92 \
  -a 94 \
  -n 1000 \
  -b 0.75 \
  -B 0.01 \
  -t 12 \
  --sort-memory 1G \
  --include-low-detection \
  --stats PRI-TJPGK-CATN-160-162.stats.tsv.gz \
  --stats-filtered PRI-TJPGK-CATN-160-162.stats-filtered.tsv.gz \
  --bam-filtered PRI-TJPGK-CATN-160-162.filtered.bam
```

<br/>
<details>
  <summary>Expand for an explanation of the parameters</summary>
<div class="highlight highlight-source-shell notranslate position-relative overflow-auto" dir="auto">
<pre>
There's a lot going on in this last command. We use <b>-N</b> to sort the filtered BAM files by name, so it can be used by metaDMG. The `-r` specifies where we can find the non-concatenated length of the references for the abundance estimation. With `-A` we will only keep those reads with at least 92% ANI and `-a`  will keep those references with at least 94% of average ANI. The `-n` will keep only those references with at least 100 reads mapping.  
</pre>
</div>
</details>

<br />

Let's have a look at the results of the filtering:

```bash
zcat PRI-TJPGK-CATN-160-162.stats-filtered.tsv.gz \
  | csvtk cut -t -T -f "reference,n_reads,read_ani_mean,read_ani_std,coverage_mean,breadth,exp_breadth,breadth_exp_ratio,norm_entropy,norm_gini,cov_evenness,tax_abund_tad" \
  | csvtk grep -r -t -v -f reference -p _plas -p _mito \
  | csvtk sort -t -T -k "n_reads:Nr" \
  | tabview -
```

We will explore four different examples to understand the effect of each filter. We will get the references `GCA_002781685.1`, `IMGVR_UViG_3300027782_000260`, `GCA_014380485.1` and one artificial difficult case.

```bash
printf "GCA_002781685.1\nIMGVR_UViG_3300027782_000260\nGCA_014380485.1" > ref-list.txt
getRPercId --bam PRI-TJPGK-CATN-160-162.sorted.rmdup.bam --reference-list ref-list.txt --threads 5 --sort-memory 1G
```

And let's explore the coverage patterns:

```bash
samtools coverage -w 0 -m GCA_002781685.1.bam 
samtools coverage -w 0 -m GCA_014380485.1.bam
samtools coverage -w 0 -m IMGVR_UViG_3300027782_000260.bam 
```

```bash
conda deactivate
```

## Damage


No that we have our set of refined references, is time to authenticate them, this means to look for [damage](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3685887/) patterns. We recently developed a new method that can estimate damage over thousands of taxa (LCA mode), references (local mode) or provide a global estimate (global mode).

Let's activate the conda environment that we need:

```bash
conda activate metaDMG
```

We will use the LCA mode to have an overview of the potential taxa that might show damage in the sample. First, we need to create the config file:

```bash
metaDMG config --config-file PRI-TJPGK-CATN-160-162.lca.yaml \
  --custom-database \
  --names data/mapping/taxonomy/names.dmp \
  --nodes data/mapping/taxonomy/nodes.dmp \
  --acc2tax data/mapping/taxonomy/acc2taxid.map.gz \
  --metaDMG-cpp /usr/local/bin/metaDMG-cpp \
  --parallel-samples 1 \
  --cores-per-sample 16 \
  --output-dir PRI-TJPGK-CATN-160-162.lca \
  --max-position 35 \
  --lca-rank '' \
  --min-similarity-score 0.92 \
  --damage-mode lca \
  --weight-type 1 \
  PRI-TJPGK-CATN-160-162.filtered.bam
```

And compute the results:

```bash
metaDMG compute PRI-TJPGK-CATN-160-162.lca.yaml
```

Let's launch the interactive dashboard and have a look at the results:
```bash
sudo /var/lib/miniforge/envs/metaDMG/bin/metaDMG dashboard -p 443 \
  --results PRI-TJPGK-CATN-160-162.lca/results/
```









```
metaDMG config --config-file PRI-TJPGK-CATN-160-162.local.yaml \
  --metaDMG-cpp /usr/local/bin/metaDMG-cpp \
  --parallel-samples 1 \
  --cores-per-sample 5 \
  --output-dir PRI-TJPGK-CATN-160-162.local \
  --max-position 35 \
  --min-similarity-score 0.92 \
  --damage-mode local \
  PRI-TJPGK-CATN-160-162.filtered.bam
```

Let's compute:
```bash 
metaDMG compute PRI-TJPGK-CATN-160-162.local.yaml
```

And we will export the results to a CSV:

```bash
metaDMG convert --add-fit-predictions \
  --output PRI-TJPGK-CATN-160-162.csv.gz \
  --results PRI-TJPGK-CATN-160-162.local/results
```

And also run the LCA mode:






And map the reads using bowtie2:

```bash
bowtie2 -x gtdb-r202-organelles-viruses \
    -p 8 \
    -q -U RISE505_MA873_L1-cherry.fq.gz \
    -k 250 --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.05" --very-sensitive --no-unal \
    | samtools view -F 4 -b \
    | samtools sort -@ 32 -m 8G -o RISE505_MA873_L1.bam
```

<details>
  <summary>Click to download the intermediate results</summary>
<div class="highlight highlight-source-shell notranslate position-relative overflow-auto" dir="auto">
<pre>wget http://files.metagenomics.eu/ebame8/ebame8-aDNA-tutorials/RISE505_MA873_L1-cherry.bam</pre>
</div>
</details>

<br/>

There's a lot going on in this last command. First, with `-k` we ask for `250` alignments per read. This is because many of those reads are going to be mapping equally well to multiple references. With this in mind, we will filter many of these noise references with `bam-filter` and use the ability of metaDMG to identify damage over different taxonomic ranks using [LCA](https://en.wikipedia.org/wiki/Lowest_common_ancestor). The next set of parameters (`--np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.05"`) modify how `bowtie2` scores the alignments. In this case, we ask that bowtie only reports those alignments with at least 95% identity. Finally, we ask for very sensitive alignments with `--very-sensitive` and we don't want to report unaligned reads with `--no-unal`. The next part of the command is to convert the SAM file to a BAM file and sort it. We will use `samtools` for this.


Let's check how much did we align:
```
3290885 reads; of these:
  3290885 (100.00%) were unpaired; of these:
    2536 (0.08%) aligned 0 times
    918379 (27.91%) aligned exactly 1 time
    2369970 (72.02%) aligned >1 times
99.92% overall alignment rate
```

This is not a realistic example, so usually you will not get this high alignment rate. The one for the real dataset is:

```
877238976 reads; of these:
  877238976 (100.00%) were unpaired; of these:
    838095918 (95.54%) aligned 0 times
    11816165 (1.35%) aligned exactly 1 time
    27326893 (3.12%) aligned >1 times
4.46% overall alignment rate
```

Let's have a look how many alignments we have in the BAM file:

```bash
# 115,828,894
samtools view RISE505_MA873_L1-cherry.bam | wc -l 
```


After we got our reads mapped and sorted, we will remove duplicates with [Picard](https://gatk.broadinstitute.org/hc/en-us/articles/360037052812-MarkDuplicates-Picard-). We already have removed many duplicates when we extended and dereplicated the reads, but is always need to have a second look.

```bash
picard -Xms2g -Xmx100g MarkDuplicates \
    -INPUT RISE505_MA873_L1.bam \
    -OUTPUT RISE505_MA873_L1.dedup.tmp.bam \
    -METRICS_FILE RISE505_MA873_L1.dedup.metrics \
    -ASO coordinate \
    -VALIDATION_STRINGENCY LENIENT \
    -MAX_FILE_HANDLES_FOR_READ_ENDS_MAP 1000 \
    -REMOVE_DUPLICATES TRUE
```


<details>
  <summary>Click to download the intermediate results</summary>
<div class="highlight highlight-source-shell notranslate position-relative overflow-auto" dir="auto">
<pre>wget http://files.metagenomics.eu/ebame8/ebame8-aDNA-tutorials/vanilla-organelles-virus/RISE505_MA873_L1.dedup.bam</pre>
</div>
</details>

<br/>

As expected, we didn't remove so many duplicates in this reduced dataset. Let's check what happened in the real one:


Now is time to remove some noise. As we set `-k 250` for the mapping step, we will have lots of unspecific mappings. Also we will have references with uneven coverage or that the reads are clumped in a few regions. In the next command we will remove those references with less than 10000 reads, a breadth_exp_ratio > 0.75 and a coverage evenness > 0.25: 

```bash
filterBAM --chunk-size 1 \
  -r vanilla-organelles-virus/pkg/misc/gtdb-r202-organelles-viruses.len.map \
  -N -m 1G -t 8 -n 10000 -b 0.75 -c 0.25 RISE505_MA873_L1-cherry.dedup.bam
```

```
INFO ::: 2022-10-27 15:20:50 ::: Loading BAM file
INFO ::: 2022-10-27 15:20:51 ::: Found 125,408 reference sequences
INFO ::: 2022-10-27 15:20:51 ::: Removing references without mappings or less than 10000 reads...
INFO ::: 2022-10-27 15:20:52 ::: Keeping 1,627 references
INFO ::: 2022-10-27 15:20:52 ::: Getting stats for each reference...
INFO ::: 2022-10-27 15:28:05 ::: Writing reference statistics to RISE505_MA873_L1-cherry.dedup_stats.tsv.gz
INFO ::: 2022-10-27 15:28:05 ::: Finding knee point for the gini and entropy values...
INFO ::: 2022-10-27 15:28:05 ::: Knee point found: gini=0.5, entropy=0.848
INFO ::: 2022-10-27 15:28:05 ::: Knee point figure saved at kneedle.png
INFO ::: 2022-10-27 15:28:07 ::: Filtering stats...
INFO ::: 2022-10-27 15:28:07 ::: min_read_count >= 10000 & min_read_length >= 30 & min_read_ani >= 90.0 & min_expected_breadth_ratio >= 0.75 &  min_breadth >= 0 & min_coverage_evenness >= 0.25 & min_norm_entropy >= 0.848 & min_norm_gini <= 0.5
INFO ::: 2022-10-27 15:28:07 ::: Saving filtered stats...
INFO ::: 2022-10-27 15:28:07 ::: Writing filtered BAM file... (be patient)
INFO ::: 2022-10-27 15:28:07 ::: Filtering BAM file...
INFO ::: 2022-10-27 15:28:20 ::: Sorting BAM file by read name...
INFO ::: 2022-10-27 15:28:27 ::: ALL DONE.
```


Let's see how much noise did we remove:

```bash
#nalns: 3,550,583
samtools view RISE505_MA873_L1-cherry.dedup.filtered.bam | wc -l
# 69,178
samtools view RISE505_MA873_L1-cherry.dedup.bam | cut -f3 | sort -u | wc -l
# 1,627
zcat RISE505_MA873_L1-cherry.dedup_stats.tsv.gz | sed '1d' | wc -l
# 13
zcat RISE505_MA873_L1-cherry.dedup_stats-filtered.tsv.gz | sed '1d' | wc -l
```

We removed quite a large number of references. FilterBAM produces a large number of values for each reference:

```bash
zcat RISE505_MA873_L1-cherry.dedup_stats-filtered.tsv.gz  | tabview -
```

The ones that are interesting to look at are:

```bash
zcat RISE505_MA873_L1-cherry.dedup_stats-filtered.tsv.gz \
  | csvtk cut -t -T -f "reference,n_reads,read_ani_mean,read_ani_std,coverage_mean,breadth,breadth_exp_ratio,norm_entropy,norm_gini,cov_evenness,tax_abund_read" \
  | csvtk sort -t -T -k "n_reads:Nr" \
  | tabview -
```

To which organisms do the accessions belong?

### Assessing damage

No that we have our set of refined references, is time to authenticate them, this means to look for [damage](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3685887/) patterns. We recently developed a new method that can estimate damage over thousands of taxa (LCA mode), references (local mode) or provide a global estimate (global mode).

We will use the LCA mode to have an overview of the potential taxa that might show damage in the sample. First, we need to create the config file:

```bash
metaDMG config --config-file RISE505_MA873_L1-cherry-config.lca.weight-1.yaml \
  --custom-database \
  --names vanilla-organelles-virus/pkg/taxonomy/names.dmp \
  --nodes vanilla-organelles-virus/pkg/taxonomy/nodes.dmp \
  --acc2tax vanilla-organelles-virus/pkg/taxonomy/acc2taxid.map.gz \
  --metaDMG-cpp /home/ubuntu/opt/bin/metaDMG-cpp \
  --parallel-samples 1 \
  --cores-per-sample 8 \
  --output-dir RISE505_MA873_L1-cherry.tp-mdmg.lca.weight-1 \
  --max-position 35 \
  --lca-rank '' ' ' \
  --min-similarity-score 0.95 \
  --damage-mode lca \
  --weight-type 1 \
  --bayesian RISE505_MA873_L1-cherry.dedup.filtered.bam
```

And compute the results:

```bash
metaDMG compute RISE505_MA873_L1-cherry-config.lca.weight-1.yaml
```

Let's launch the interactive dashboard and have a look at the results:
```bash
sudo /var/lib/miniforge/envs/metaDMG/bin/metaDMG dashboard -p 443 \
  --results PRI-TJPGK-CATN-160-162.lca/results/
```

> On your browser use the VM IP address and the 443 port: xxx.xxx.xxx.xxx:443


Do we have any taxa with damage?


Now we will estimate damage at reference level with the local mode:

```bash
metaDMG config --config-file PRI-TJPGK-CATN-160-162.local.yaml \
  --metaDMG-cpp /usr/local/bin/metaDMG-cpp \
  --parallel-samples 1 \
  --cores-per-sample 5 \
  --output-dir PRI-TJPGK-CATN-160-162.local \
  --max-position 35 \
  --min-similarity-score 0.92 \
  --damage-mode local \
  PRI-TJPGK-CATN-160-162.filtered.bam
```

Let's compute:

```bash
metaDMG compute PRI-TJPGK-CATN-160-162.local.yaml
```

And we will export the results to a CSV:

```bash
metaDMG convert --add-fit-predictions \
  --output PRI-TJPGK-CATN-160-162.csv.gz \
  --results PRI-TJPGK-CATN-160-162.local/results
```

And finally we will use this CSV to extract the reads that belong to the genus *Yersinia*:

```
dReads -m PRI-TJPGK-CATN-160-162.csv.gz \
  -t 16 -M 1G \
  -b PRI-TJPGK-CATN-160-162.filtered.bam \
  -f '{ "MAP_damage": 0.1, "MAP_significance": 2 }' \
  --prefix PRI-TJPGK-CATN-160-162 \
  --taxonomy-file data/mapping/misc/aegenomics.tax.tsv \
  --rank '{"genus": ["g__Yersinia"]}'
```

## Session 2
### Introduction

In this tutorial we will analyse ancient plague DNA.

### Set up

First load the environment if not loaded:

```bash
conda activate mapping
```

We will map our putative ancient plague sequencing reads against the reference genomes of three different species of Yersinia

- *Yersinia pestis*, the causative agent of plague (`GCF000009065.1`)
- *Yersinia pseudotuberculosis*, the closest relative species of *Y pestis* and a rare, usually mild food-borne pathogen (`GCF_000834295.1`)
- *Yersinia intermedia*, a more distantly related species commonly found in the environment (`GCF_009730055.1`)

Download the reference genomes

```bash
mkdir -p ~/ebame8-adna/saturday/data
mkdir -p ~/ebame8-adna/saturday/results
cd ~/ebame8-adna/saturday/data

wget http://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/009/065/GCF_000009065.1_ASM906v1/GCF_000009065.1_ASM906v1_genomic.fna.gz
wget http://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/834/295/GCF_000834295.1_ASM83429v1/GCF_000834295.1_ASM83429v1_genomic.fna.gz
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/730/055/GCF_009730055.1_ASM973005v1/GCF_009730055.1_ASM973005v1_genomic.fna.gz

gunzip *gz

wget http://files.metagenomics.eu/ebame8/RISE505.fq.gz
```

We will use `bowtie2` to map our sequencing reads to these reference genomes. To do so we first need to build an index for each reference

```bash
bowtie2-build GCF_000009065.1_ASM906v1_genomic.fna GCF_000009065.1_ASM906v1
bowtie2-build GCF_000834295.1_ASM83429v1_genomic.fna GCF_000834295.1_ASM83429v1
bowtie2-build GCF_009730055.1_ASM973005v1_genomic.fna GCF_009730055.1_ASM973005v1
cd ..
```

### Read mapping

We're now ready to map our reads. The following command will map reads using `bowtie2` in `end-to-end` mode, and stream the output into `samtools` to convert into a sorted BAM file.

```bash
bowtie2 -x data/GCF_000009065.1_ASM906v1 -p 4 --end-to-end -U data/RISE505.fq.gz | samtools view -bh | samtools sort - > results/RISE505.GCF_000009065.1_ASM906v1.mapped.sort.bam
```

We can get a quick summary on the resulting coverage using

```bash
samtools coverage results/RISE505.GCF_000009065.1_ASM906v1.mapped.sort.bam | column -t
```

Importantly, the coverage on this output will be overestimated, as we expect some proportion of the mapped reads to be PCR duplicates originating from the same DNA molecule. For downstream analyses, we first have to flag or remove those duplicate reads, e.g. using

```bash
samtools rmdup -s results/RISE505.GCF_000009065.1_ASM906v1.mapped.sort.bam  results/RISE505.GCF_000009065.1_ASM906v1.mapped.sort.rmdup.bam
```

We can see from the output that ~ 12% of reads were duplicates and removed from the file, resulting in a slightly reduced coverage

```bash
samtools coverage results/RISE505.GCF_000009065.1_ASM906v1.mapped.sort.rmdup.bam | column -t
```

We can also examine the coverage across the reference genome using
a simple graphical view

```bash
samtools coverage -m results/RISE505.GCF_000009065.1_ASM906v1.mapped.sort.rmdup.bam
```

Let's map the reads to the other two reference genomes, combining converting, sorting and duplicate removal into a single command

```bash
bowtie2 -x data/GCF_000834295.1_ASM83429v1 -p 4 --end-to-end -U data/RISE505.fq.gz | samtools view -bh | samtools sort - | samtools rmdup -s - results/RISE505.GCF_000834295.1_ASM83429v1.mapped.sort.rmdup.bam
bowtie2 -x data/GCF_009730055.1_ASM973005v1 -p 4 --end-to-end -U data/RISE505.fq.gz | samtools view -bh | samtools sort - | samtools rmdup -s - results/RISE505.GCF_009730055.1_ASM973005v1.mapped.sort.rmdup.bam
```

### Damage estimates

To authenticate our data we need to examine whether the mapped reads show fragment lengths and post-mortem damage patterns typical of ancient DNA. We use `mapDamage2` to compute and visualise those patterns

```bash
 mapDamage -i results/RISE505.GCF_000009065.1_ASM906v1.mapped.sort.rmdup.bam -r data/GCF_000009065.1_ASM906v1_genomic.fna --no-stats -d results/RISE505.GCF_000009065.1_ASM906v1
 mapDamage -i results/RISE505.GCF_000834295.1_ASM83429v1.mapped.sort.rmdup.bam -r data/GCF_000834295.1_ASM83429v1_genomic.fna --no-stats -d results/RISE505.GCF_000834295.1_ASM83429v1
 mapDamage -i results/RISE505.GCF_009730055.1_ASM973005v1.mapped.sort.rmdup.bam -r data/GCF_009730055.1_ASM973005v1_genomic.fna --no-stats -d results/RISE505.GCF_009730055.1_ASM973005v1
```

You can check the plots generated by mapDamage2 here:

```
http://files.metagenomics.eu/ebame8/RISE505.GCF_000009065.1_ASM906v1.tar.gz
http://files.metagenomics.eu/ebame8/RISE505.GCF_000834295.1_ASM83429v1.tar.gz
http://files.metagenomics.eu/ebame8/RISE505.GCF_009730055.1_ASM973005v1.tar.gz
```


### Detailed coverage statistics

The `BEDTools` suite is a very useful toolkit for obtaining more detailed coverage statistics that can be used in downstream analyses. First, we will use the `genomecov` tool to compute histograms for the number of bases covered at a certain coverage for all contigs in the assembly, as well as genome-wide. We will apply a mapping quality filter (MQ >= 20) to restrict our analyses to reads mapped with high confidence

```bash
samtools view -q20 -bh results/RISE505.GCF_000009065.1_ASM906v1.mapped.sort.rmdup.bam | bedtools genomecov -ibam stdin > results/RISE505.GCF_000009065.1_ASM906v1.mapped.sort.rmdup.genomecov.tsv
samtools view -q20 -bh results/RISE505.GCF_000834295.1_ASM83429v1.mapped.sort.rmdup.bam | bedtools genomecov -ibam stdin > results/RISE505.GCF_000834295.1_ASM83429v1.mapped.sort.rmdup.genomecov.tsv
samtools view -q20 -bh results/RISE505.GCF_009730055.1_ASM973005v1.mapped.sort.rmdup.bam | bedtools genomecov -ibam stdin > results/RISE505.GCF_009730055.1_ASM973005v1.mapped.sort.rmdup.genomecov.tsv
```

We can  stratify these statistics further by genomic features (such as genes) provided in a `gff` file. Let's download the genomic annotations for the *Yersinia pestis* CO92 reference genome in `gff` format

```bash
cd data
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/009/065/GCF_000009065.1_ASM906v1/GCF_000009065.1_ASM906v1_genomic.gff.gz
gunzip GCF_000009065.1_ASM906v1_genomic.gff.gz
cd ..
```

We compute coverage histograms for all features in the `gff` file using

```bash
samtools view -q20 -bh results/RISE505.GCF_000009065.1_ASM906v1.mapped.sort.rmdup.bam | bedtools coverage -a data/GCF_000009065.1_ASM906v1_genomic.gff -b stdin -hist > results/RISE505.GCF_000009065.1_ASM906v1.mapped.sort.rmdup.genes.coverage.tsv
```

Now we have all primary results in place for further analysis and visualisation using R. You can download the necessary data and scripts to your computer using one of the following links [zip](http://files.metagenomics.eu/ebame8/ancient_pathogens.zip) or [tar.gz](http://files.metagenomics.eu/ebame8/ancient_pathogens.tar.gz)