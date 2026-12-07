# TimemaColorPatternTimeseries
Combined analyses of color and pattern in *Timema cristinae*, genetic mapping, comparative alignments and time series

# Color and pattern time series

We are using the *T. cristinae* time series data to test for evidence of rapid evolution combined with balanced processes/stasis at longer time scales. I initially was thinking about this in the context of predictability and ARMA models, but even a few gaps in the time series mess those up. So, instead I am focusing on how rates or change depend or don't on time (i.e., rate-scaling thinking).

Here is a current hierarchical Bayesian version of the analysis: [R script](RatesCris25-err.R), [stan model](hlm2.stan). I am pretty happy with this. It even accounts for sampling error by simulating expected change by sampling error (binomial sampling based on the sample sizes). Note that for this, I subtract off the effects of sampling for individual replicate simulations, set negative change to 0, and then take the mean across replicates.

The results thus far are in `gompert-group4/projects/timema_color_pattern_complexity/timema_arma`.

# Genomic time series

We have 9 years of GBS data from FHA:

| Year | Notes | N | File path | Metadata |
|:--:|---------|:-:|-----------|----------|
| 2011 | [Gompert et al 2014](https://onlinelibrary.wiley.com/doi/full/10.1111/ele.12238) | 500 | `/gompert-group4/data/timema/timema_experiments/within_generation/ecology_letters_gbs/fq/` | |
| 2013 | [Comeault et al 2015](https://www.cell.com/current-biology/fulltext/S0960-9822(15)00661-2) | 602 | `/gompert-group3/data/sheffield/timema/2013fha_gwas/02_ids_reads/cristinae` | |
| 2015 | Unpub. | 76 | `/gompert-group3/data/sheffield/rawseq/2021_FHA_time-series/TICR/` | |
| 2016 | Unpub. | 60 | `/gompert-group3/data/sheffield/rawseq/2021_FHA_time-series/TICR/` | |
| 2017 | Unpub. | 90 | `/gompert-group3/data/sheffield/rawseq/2021_FHA_time-series/TICR/` | |
| 2018 | Unpub. | 145 | `/gompert-group3/data/sheffield/rawseq/2021_FHA_time-series/TICR/` | |
| 2019 | Unpub. | 150 | `/gompert-group3/data/sheffield/rawseq/2021_FHA_time-series/TICR/` | |
| 2022 | Unpub. | 226 | `/gompert-group6/data/timema_stripe_exp_2022/` | |
| 2023 | Unpub., new data | 1954 (189 FHA) | `/gompert-group6/data/tcr_gbs_timeseries_2026/projet_DUL/` | [LD2023_metadata.xlsx](https://github.com/user-attachments/files/32208882/LD2023_metadata.xlsx) [Tcristinae_LD2023_DNA_ID.xlsx](https://github.com/user-attachments/files/32208881/Tcristinae_LD2023_DNA_ID.xlsx) |

I am initially processing all of this in `/scratch/general/nfs1/u6000989/tcr_fha_timeseries/` but this is part of the project `/uufs/chpc.utah.edu/common/home/gompert-group4/projects/timema_color_pattern_complexity/gbs_time_series` and all of the data processing scripts will be kept in there. This is also connected to past work from Marion, which is in `/uufs/chpc.utah.edu/common/home/gompert-group3/projects/timema_timeseries_Ne`. 

For alignment and variant calling, I am using a green (unstriped) genome from [Gompert et al 2025](https://www.science.org/doi/full/10.1126/science.adp3745): `/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/t_crist_gus_hap_cen4280/HiRise/Hap2/chroms_final_assembly.fasta.masked`.

I used the `aln` and `samse` algorithms from `bwa` to align the sequence data to the reference genome. Here are the example scripts for the 2011 samples, the others are the same:

```bash
#!/bin/bash 
#SBATCH --time=72:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=14
#SBATCH --mem=120000
#SBATCH --account=gompert
#SBATCH --qos=notchpeak
#SBATCH --partition=notchpeak
#SBATCH --job-name=bwa
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=zach.gompert@usu.edu

ml bwa
## version Version: 0.7.19-r1273

cd /scratch/general/nfs1/u6000989/tcr_fha_timeseries/dat_fha_2011

perl /uufs/chpc.utah.edu/common/home/gompert-group4/projects/timema_color_pattern_complexity/gbs_time_series/data_scripts/bwa_aln_fork.pl *astq
```
Which runs:

```perl
#!/usr/bin/perl
#
# bwa aln and samse
#


use Parallel::ForkManager;
my $max = 28;
my $pm = Parallel::ForkManager->new($max);

my $genome  = "/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/t_crist_gus_hap_cen4280/HiRise/Hap2/chroms_final_assembly.fasta.masked";

FILES:
foreach $fq (@ARGV){
	$pm->start and next FILES; ## fork
	if ($fq =~ m/(\S+)\.fastq/){
		$ind = "fha2011_$1";
	}
	else {
        die "Failed to match $file\n";
	}
	system "bwa aln -n 5 -l 20 -k 2 -t 1 -q 10 -f a_$ind".".sai $genome $fq\n";
    system "bwa samse -n 1 -r \'\@RG\\tID:$ind\\tPL:ILLUMINA\\tLB:$ind\\tSM:$ind"."\' -f a_$ind".".sam $genome a_$ind".".sai $fq\n";
    $pm->finish;  
}

$pm->wait_all_children;
```

Next, I compressed sorted and indexed the alignment files:

```bash
#!/bin/sh
#SBATCH --time=96:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=240000
#SBATCH --account=gompert-np
#SBATCH --partition=gompert-np
#SBATCH --qos=gompert-np
#SBATCH --job-name=sam2bam
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=zach.gompert@usu.edu

module load samtools/1.16
## 1.16

cd /scratch/general/nfs1/u6000989/tcr_fha_timeseries/aln
perl Sam2BamFork.pl *.sam
```
which runs:
```perl 
#!/usr/bin/perl
#
# convert sam to bam, then sort and index 
#


use Parallel::ForkManager;
my $max = 48;
my $pm = Parallel::ForkManager->new($max);

FILES:
foreach $sam (@ARGV){
	$pm->start and next FILES; ## fork
	$sam =~ m/^([A-Za-z0-9_\-]+\.)sam/ or die "failed to match $fq\n";
	$base = $1;
	system "samtools view -b -O BAM -o $base"."bam $sam\n";
	system "samtools sort -O BAM -o $base"."sorted.bam $base"."bam\n";
	system "samtools index -b $base"."sorted.bam\n";
	$pm->finish;
}

$pm->wait_all_children;
```
Lastly, I performed variant calling with the 2038 FHA time series samples with `bcftools`:

```bash
#!/bin/sh
#SBATCH --time=240:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=120000
#SBATCH --account=gompert
#SBATCH --partition=gompert-grn
#SBATCH --qos=gompert-grn
#SBATCH --job-name=bcf
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=zach.gompert@usu.edu

module load bcftools/1.16
## 1.16

cd /scratch/general/nfs1/u6000989/tcr_fha_timeseries/aln

bcftools mpileup -b bams_fha_ts -C 50 -d 500 -f /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/t_crist_gus_hap_cen4280/HiRise/Hap2/chroms_final_assembly.fasta.masked -q 20 -Q 30 -I -Ou -a DP,AD,ADF,ADR | bcftools call -v -c -p 0.01 -P 0.001 -O v -o tcr_fha_ts.vcf
```
I then filtered variants using my standard approach:

```perl
#!/usr/bin/perl

use warnings;
use strict;

# this program filters a vcf file based on overall sequence coverage, number of non-reference reads, number of alleles, and reverse orientation reads

# usage vcfFilter.pl infile.vcf
#
# change the marked variables below to adjust settings
#

#### stringency variables, edits as desired
## 602 inds, 2x
my $minCoverage = 1204; # minimum number of sequences; DP
my $minAltRds = 10; # minimum number of sequences with the alternative allele; AC
my $notFixed = 1.0; # removes loci fixed for alt; AF
my $bqrs = 4; # z for base quality rank sum test; BQBZ
my $mqrs = 4; # z for mapping quality rank sum test; MQBZ
my $rprs = 4; # z for read position rank sum test; RPBZ
my $mq = 30; # minimum mapping quality; MQ
my $miss = 120; # maximum number of individuals with no data
##### this set is for GBS
my $d;

my @line;

my $in = shift(@ARGV);
open (IN, $in) or die "Could not read the infile = $in\n";
$in =~ m/^([a-zA-Z_0-9\-]+\.vcf)$/ or die "Failed to match the variant file\n";
open (OUT, "> filtered2x_$1") or die "Could not write the outfile\n";

my $flag = 0;
my $cnt = 0;

while (<IN>){
        chomp;
        $flag = 1;
        if (m/^\#/){ ## header row, always write
                $flag = 1;
        }
        elsif (m/^hap/){ ## this is a sequence line, you migh need to edit this reg. expr.
		#elsif (m/^Sc/){ ## this is a sequence line, you migh need to edit this reg. expr.
                $flag = 1;
                $d = () = (m/\d\/\d:0,0,0:0/g); ## for bcftools call
                if ($d >= $miss){
                        $flag = 0;
                        ##print "fail missing : ";
                }
                if (m/[ACTGN]\,[ACTGN]/){ ## two alternative alleles identified
                        $flag = 0;
                        #print "fail allele : ";
                }
                @line = split(/\s+/,$_);
                if(length($line[3]) > 1 or length($line[4]) > 1){
                        $flag = 0;
                        #print "fail INDEL : ";
                }
                m/DP=(\d+)/ or die "Syntax error, DP not found\n";
                if ($1 < $minCoverage){
                        $flag = 0;
                        #print "fail DP : ";
               }
## bcftools call version

                m/DP4=\d+,\d+,(\d+),(\d+)/ or die "Syntax error DP4 not found\n";
                if(($1 + $2) < $minAltRds){
                        $flag = 0;
                }
                m/AF1*=([0-9\.e\-]+)/ or die "Syntax error, AF not found\n";
                if ($1 == $notFixed){
                        $flag = 0;
                #       print "fail AF : ";
                }
		if(m/BQBZ=([0-9e\-\.]*)/){
			if (abs($1) > $bqrs){
				$flag = 0;
#				print "fail BQRS : ";
			}
		}
		if(m/MQBZ=([0-9e\-\.]*)/){
			if (abs($1) > $mqrs){
				$flag = 0;
#				print "fail MQRS : ";
			}
		}
		if(m/RPBZ=([0-9e\-\.]*)/){
			if (abs($1) > $rprs){
				$flag = 0;
#				print "fail RPRS : ";
			}
		}	
		if(m/MQ=([0-9\.]+)/){
			if ($1 < $mq){
				$flag = 0;
#				print "fail MQ : ";
			}
		}
                else{
                        $flag = 0;
                        print "faile no MQ : ";
                }
                if ($flag == 1){
                        $cnt++; ## this is a good SNV
                }
        }
        else{
                print "Warning, failed to match the chromosome or scaffold name regular expression for this line\n$_\n";
                $flag = 0;
        }
        if ($flag == 1){
                print OUT "$_\n";
        }
}
close (IN);
close (OUT);
```

This left me with 28,360 variants in `filtered2x_tcr_fha_ts.vcf`. This is fewer than I might have expected, but we are dealing with a single population. But I do wonder how much minor differences in SNPs/sequencing across the annual data sets is causing a large proportion of putative SNPs to be filtered out (we did have 4,168,455 from the initial call). Still I think this is fine for SV genotypes and thus for our current goals.

I then xxxx.


# Timema cristinae comparative alignments (will likely save this for later)

I am conducting comparative alignments of all of our phased (haplotype resolved) *Timema cristinae* genomes. This is an ongoing enterprise. I am starting with a bunch of pairwise alignments, but also am trying various approaches to align many genomes together.

## Genomes

We have four phased genomes that were part of [Gompert et al. 2025](https://www.science.org/doi/full/10.1126/science.adp3745). We also have newer phased genomes from Edinburgh genomics, which are in `/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edinburgh`. The cen* genomes are from Dovetail, the rest are Edinburh. Here is a summary of where things stand four our 17x2=34 phased *T. cristinae* genomes:

| ID | Location | Phenotype | Cactus aligns | SibeliaZ aligns | Annotation | 
|---------|-----|---------|:-:|:-:|:-:|
| cen4119 | VP  | Stripe  | Y | Y | h1 |
| cen4280 | VP  | Green   | Y | Y | h1 |
| cen4120 | R12 | Green   | Y | Y | h1 |
| cen4122 | R23 | Stripe  | Y | Y |  |
| 24_0016 | VP  | Green   | Y | Y | Y |
| 24_0028 | VP  | Green   | Y | Y | Y |
| 24_0029 | VP  | Green   | Y | Y | pending |
| 24_0030 | VP  | Green   | Y | Y |  |
| 24_0038 | VP  | Melanic | Y | Y | h1 |
| 24_0039 | VP  | Melanic | Y | Y | Y |
| 24_0072 | R12 | Stripe  | Y | Y | Y |
| 24_0073 | R12 | Green   | Y | Y | Y |
| 24_0087 | VP  | Stripe  | Y | Y | Y |
| 24_0089 | VP  | Stripe  | Y | Y |  |
| 24_0175 | FH  | Stripe  | Y | Y | Y |
| 24_0176 | FH  | Stripe  | Y | Y | h1 |
| 24_0179 | FH  | Stripe  | Y | Y |  |

My first step with each genome is to split the fasta into files per haplotype and then to run repeat masking. This is done with `repeatmasker` (version 4.0.7); here is an example with six phased genomes:

```bash
#!/bin/sh 
#SBATCH --time=96:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=20
#SBATCH --mem=384000
#SBATCH --account=gompert
#SBATCH --qos=gompert-grn
#SBATCH --partition=gompert-grn
#SBATCH --job-name=repeat
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=zach.gompert@usu.edu

module load repeatmasker

#version 4.0.7
cd /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/repeat_mask

## run repeat masker on each genome sequencei
## uses library from the 2020 Science paper developed by Victor

MAX_JOBS=4

genomes=(
	"/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0028/Hap1Chr.fasta"
	"/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0028/Hap2Chr.fasta"
	"/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0029/Hap1Chr.fasta"
	"/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0029/Hap2Chr.fasta"
	"/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0030/Hap1Chr.fasta"
	"/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0030/Hap2Chr.fasta"
)

for file in "${genomes[@]}"; do

	RepeatMasker -s -e ncbi -xsmall -pa 24 -lib RepeatLibMergeCentroidsRM.lib $file &
	# Limit the number of background jobs
	while (( $(jobs -rp | wc -l) >= MAX_JOBS )); do
		wait -n
  	done
done

# Wait for all remaining background jobs to finish
wait
```
  
## Comparative alignments with Cactus

As a first pass aimed at identifying homologous chromosomes (and some additional details), I am using `Cactus` to conduct pairwise genome alignments. We now have too many genomes to do this in a fully exhaustive manner, but we can do a sufficient number to track homology across all of the genomes. See [runCactusEdr2.sh](runCactusEdr2.sh)-[runCactusEdr8.sh](runCactusEdr8.sh) for eaxamples.

Summaries of what I have so far are here: [SynPlotTcrEd.R](SynPlotTcrEd.R) and [SynPlotTcrEd2.R](SynPlotTcrEd2.R). I am in the process of creating a table (below) tracking homology across all of the genomes. For the Dovetail genomes (cen IDs), chromosome assignments are by haplotype, but the the Edinburgh genomes they are not, as in the latter case homologous scaffolds have the same numbers already.

| ID | ch1 | ch2 | ch3 | ch4 | ch5 | ch6 | ch7 | ch8 | ch9 | ch10 | ch11 | ch12 | ch13 | 
|---------|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| cen4119-h1 | 13 | 5 | 3 | 1 | 12 | 4 | 10 | 11| 8 | 7 | 9 | 6 | 2 |
| cen4119-h2 | 13 | 6 | 2 | 1 | 12 | 5 | 8 | 4 | 9 | 7 | 10 | 11 | 3 |
| cen4280-h1 | 22 | 23 | 16 | 64 | 5 | 11 | 54 | 7 | 46 | 15 | 2 | 1 | 36 |
| cen4280-h2 | 15 | 1 | 3 | 35 | 10 | 44 | 7 | 23 | 21 | 16 | 12 | 36 | 8 |
| cen4120-h1 | 4 | 11 | 1 | 1 | 6 | 7 | 10 | 3 | 9 | 8 | 5 | 12 | 2 |
| cen4120-h2 | 6 | 9 | 1 | 1 | 4 | 5 | 11 | 3 | 8 | 10 | 7 | 12 | 2 |
| cen4122-h1 | 12 | 6 | 2 | 1 | 7 | 8 | 10 | 11 | 5 |4 | 9 | 13 | 3 |
| cen4122-h2 | 10 | 8 | 1 | 1 | 2 | 5 | 7 | 9 | 4 | 3 | 6 | 12 | 11 |
| 24_0016 | 9 | 6 | 3 | 2 | 5 | 8 | 13 | 1 | 10 | 12 | 11 | 7 | 4 |
| 24_0028 | 8 | 6 | 2 | 1 | 13 | 6 | 12 | 5 | 10 | 4 | 11 | 9 | 3 |
| 24_0029 | 8 | 7 | 2 | 1 | 5 | 6 | 13 | 4 | 12 | 10 | 11 | 9 | 3 |
| 24_0030 | 7 | 6 | 1 | 2 | 13 | 4 | 12 | 5 | 10 | 8 | 11 | 9 | 3 |
| 24_0038 | 8 | 5 | 1 | 2 | 13 | 6 | 12 | 4 | 9 | 10 | 11 | 7 | 3 |
| 24_0039 | 5 | 7 | 1,3 | 1,3 | 13 | 4 | 10 | 12 | 6 | 8 | 9 | 11 | 2| 
| 24_0072 | 11 | 7 | 1 | 1 | 6 | 5 | 12 | 3 | 8 | 9 | 10 | 4 | 2 |
| 24_0073 | 9 | 6 | 1 | 1 | 5 | 4 | 11 | 3 | 7 | 8 | 10 | 12 | 2 |
| 24_0087 | 5 | 4 | 2 | 1 | 12 | 6 | 11 | 3 | 9 | 7 | 10 | 8 | 13 |
| 24_0089 | 5 | 13 | 12 | 8 | 10 | 7 | 11 | 3 | 6 | 2 | 4 | 9 | 1 |
| 24_0175 | 7 | 5 | 2 | 1 | 13 | 6 | 12 | 4 | 9 | 10 | 11 | 8 | 3 |
| 24_0176 | 8 | 5 | 2 | 1 | 13 | 6 | 12 | 4 | 10 | 9 | 11 | 7 | 3 |
| 24_0179 | 10 | 7 | 2 | 1 | 6 | 8 | 13 | 5 | 11 | 12 | 3 | 9 | 4 |


## Chromosome 8 alignments with SibeliaZ

`SibeliaZ` provides a refernce-based, many genome alignment tool that is pretty fast and accurate (see [Minkin and Medvedev 2020](https://www.nature.com/articles/s41467-020-19777-8)). I am using this for aligning all of the copies of chromosome 8 together.

For this, I first extraced chromosome 8 from all 34 of the phased, *T. cristinae* genomes, see [extractCh8.pl](extractCh8.pl) and `/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/comp_aligns/chr8haplotypes`

I then used `SibeliaZ` to generate the alignments.

```bash
#!/bin/bash 
#SBATCH --time=240:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=30
#SBATCH --account=gompert-np
#SBATCH --partition=gompert-np
#SBATCH --job-name=sibelia
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=zach.gompert@usu.edu

## sibelia comparative alignment for ch8

cd /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/comp_aligns/chr8haplotypes

## see https://github.com/medvedevgroup/SibeliaZ
## for options
## -a = 34 genomes * 4 * 2
~/source/SibeliaZ/build/bin/bin/sibeliaz -k 25 -a 272 -b 200 -m 50 -t 96 ch8_t_cris_e_240016h1.fasta ch8_t_cris_e_240016h2.fasta ch8_t_cris_e_240028h1.fasta ch8_t_cris_e_240028h2.fasta ch8_t_cris_e_240029h1.fasta ch8_t_cris_e_240029h2.fasta ch8_t_cris_e_240030h1.fasta ch8_t_cris_e_240030h2.fasta ch8_t_cris_e_240038h1.fasta ch8_t_cris_e_240038h2.fasta ch8_t_cris_e_240039h1.fasta ch8_t_cris_e_240039h2.fasta ch8_t_cris_e_240072h1.fasta ch8_t_cris_e_240072h2.fasta ch8_t_cris_e_240073h1.fasta ch8_t_cris_e_240073h2.fasta ch8_t_cris_e_240087h1.fasta ch8_t_cris_e_240087h2.fasta ch8_t_cris_e_240089h1.fasta ch8_t_cris_e_240089h2.fasta ch8_t_cris_e_240175h1.fasta ch8_t_cris_e_240175h2.fasta ch8_t_cris_e_240176h1.fasta ch8_t_cris_e_240176h2.fasta ch8_t_cris_e_240179h1.fasta ch8_t_cris_e_240179h2.fasta ch8_t_cris_h_gs1.fasta ch8_t_cris_h_gs2.fasta ch8_t_cris_h_gus1.fasta ch8_t_cris_h_gus2.fasta ch8_t_cris_r_gs1.fasta ch8_t_cris_r_gs2.fasta ch8_t_cris_r_gus1.fasta ch8_t_cris_r_gus2.fasta 
```
The results are in `/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/comp_aligns/chr8haplotypes/sibeliaz_out`

I next converted the maf file, `alignment.maf` to a syntency file for plotting:

```bash
#Usage: maf2synteny [-o out_dir] [-s simpl_params] [-b block_sizes] alignment_file
#positional arguments:
#	alignment_file	path to alignment file in maf or gff format
#
#optional arguments:
#	-o out_dir	path to the output directory [default = .]
#	-s simpl_params	path to a file with custom simplification parameters [default = not set]
#	-b block_sizes	comma-separated list of synteny block scales [default = 5000]

maf2synteny alignment.maf -o synteny
```
The results from this are here: `/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/comp_aligns/chr8haplotypes/sibeliaz_out/synteny/5000`.

I then ran [formatSynteny.pl](formatSynteny.pl) to reformat `block_coords.txt` to facilitate plotting. This produces `syn_blocks.txt`. Lastly, I generated plots of the results with [plotSynenty.R](plotSynenty.R). The `chsizes.txt` and `alt_chsizes.txt` are needed for ribbon plots.

I used the dot plots to score each ahplotype for 6 large SV (see the images below and [TcrSvCalls.csv](TcrSvCalls.csv). I treated VP_G_GUS_2 as the reference for this, but then also used R_S_GS_2 for the inverted translocation on Refugio. Of the six SVs four are reasonably variable. My SV5 (between mountain inversion) distinguishes G and S Refugio from everything else (R_S_072_2 is the exception but matches the main mountain melanic haplotype and thus this individual is a heterozygote). SV 6, the Refugio inverted translocation, distinguishes G and S on refugio, with the S bugs having the inverted translocation).  SV 3, the main mountain inverted translocation is perfectly associated with color in the sense that all individuals with two copies of this allels are melanic and all other are not. SV 2, an inverted translocation on the end of the chromosome has a marginal association with pattern on Hwy154 (see [SVRsummary.R](SVRsummary.R)). Thus, the only thing not yet fully explained is green versus stripe on Hwy154; this maps (in the past) to SV 3 (the main mountain inverted translocation) but appears to be casued by something segregating withing that region, not the inverted translocation itself. I want to dig in on zoomed SV within that region and more GWA probably to nail this dwn.

<img width="4596" height="6506" alt="aln_VP_G_GUS_2" src="https://github.com/user-attachments/assets/0d21be64-d84c-4acd-8f91-e2a357ab5e2b" />

<img width="4596" height="6474" alt="aln_R_S_GS_2" src="https://github.com/user-attachments/assets/d9856cca-b409-45db-b0b6-a76e987df39d" />

## Pangenome construction and SV calling with cactus-minigraph

I am following up on the `SibeliaZ` results, speficially the possible SV within the inverted translocation that is associated with pattern on Hwy154, by creating and identifying smaller SV from a pangenome constructed with `cactus-minigraph` (version 3.0.1). The basic approach is described [here](https://github.com/ComparativeGenomicsToolkit/cactus/blob/master/doc/pangenome.md). I had considered also using this (or a flattened/concatenated version of the pangenome) to align reads to for GWA, but I don't think the methods are quite there yet (next time). So, this is really just for calling SV, which seems better developed. I am creating two versions of the pangenome, both just for chromosome 8, one will of 34 phased *T. cristinae* genomes and one with the subset from Hwy154 (26). Here is the submission command. 

```bash
#!/bin/bash 
#SBATCH --time=144:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --mem=480000
#SBATCH --account=gompert-np
#SBATCH --partition=gompert-np
#SBATCH --qos=gompert-np
#SBATCH --job-name=cactus
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=zach.gompert@usu.edu


module load cactus/3.0.1

cd /scratch/general/nfs1/u6000989/cactus

## all genomes, chromosome 8 only
cactus-pangenome tcrAll8 ch8seqs.txt --outDir /scratch/general/nfs1/u6000989/cactus/ --outName tcrAll8 --reference ref_ch8_t_cris_h_gus2 --maxCores 48 --vcf --giraffe --gfa --gbz --chrom-og --viz

## hwy154 only, chromosome 8 only
cactus-pangenome tcrHwy8 ch8seqsHwy.txt --outDir /scratch/general/nfs1/u6000989/cactus/ --outName tcrHwy8 --reference ref_ch8_t_cris_h_gus2 --maxCores 48 --vcf --giraffe --gfa --gbz --chrom-og --viz
```

I am using mostly default options but generating all of the output. Note that it makes three versions of the graph by default: a full graph, a graph default graph (a graph with problematic sequences clipped out) and an allele frequency-filtered graph (removes SV not supported by 2 or more haplotypes) ([Hickey et al 2024](https://www.nature.com/articles/s41587-023-01793-w)). 

My focus is on insertion-deletion like structural variants. Thus, I am extracting all SVs where the reference and alternate alleles differ by at least 50 bp in length. I did this for both pangenomes, and I worked with the vcf files that were flattened, i.e., vcfbub-normalized vcf files not the raw vcf files, which contain nested variants.

```bash
ml bcftools/1.16

bcftools view -v indels tcrAll8.vcf.gz \
  | bcftools norm -m -any \
  | bcftools view -i 'abs(strlen(REF)-strlen(ALT)) >= 50' \
  -Oz -o tcrAll8.indels.50bp.vcf.gz

#Lines   total/split/realigned/skipped: 535326/261059/0/0


bcftools index -t tcrAll8.indels.50bp.vcf.gz

bcftools query \
  -f '%CHROM\t%POS\t%END\t%ID\t%REF\t%ALT[\t%GT]\n' \
  tcrAll8.indels.50bp.vcf.gz \
  > tcrAll8.indels.50bp.genotypes.tsv

bcftools view -v indels tcrHwy8.vcf.gz \
  | bcftools norm -m -any \
  | bcftools view -i 'abs(strlen(REF)-strlen(ALT)) >= 50' \
  -Oz -o tcrHwy8.indels.50bp.vcf.gz

#Lines   total/split/realigned/skipped: 535326/261059/0/0


bcftools index -t tcrHwy8.indels.50bp.vcf.gz

bcftools query \
  -f '%CHROM\t%POS\t%END\t%ID\t%REF\t%ALT[\t%GT]\n' \
  tcrHwy8.indels.50bp.vcf.gz \
  > tcrWhy8.indels.50bp.genotypes.tsv
``

The tsv files are the genotype matrixes. These give the start and stop position of the reference allele in the reference genome along with the corresponding alternative allele. Note that 0 genotypes do not necessarily (or even mostly?) meand that an indiviudal has the reference allele, but rather that it does not have the specific alternative allele. Multi-allelic loci (many of them) are encoded over multiple rows. I need to think more about how to combine this information (e.g., cluster alleles based on length or edit distance or something else). I am copying the relevant files from the pangenome to `/uufs/chpc.utah.edu/common/home/gompert-group4/projects/timema_color_pattern/pangenome/`.

I went ahead and added 3 comns to the end that give the reference allele length, alternative allele length, and the difference between them (alternative - reference); these are in the *lengths.tsv files, which I put with the others.

```bash
awk 'BEGIN{OFS="\t"} 
     NR==1 {print; next}
     {
       ref_len=length($5);
       alt_len=length($6);
       print $0, ref_len, alt_len, alt_len-ref_len
     }' tcrAll8.indels.50bp.genotypes.tsv \
> tcrAll8.indels.50bp.genotypes.with_lengths.tsv
  
  
awk 'BEGIN{OFS="\t"} 
     NR==1 {print; next}
     {
       ref_len=length($5);
       alt_len=length($6);
       print $0, ref_len, alt_len, alt_len-ref_len
     }' tcrHwy8.indels.50bp.genotypes.tsv \
> tcrHwy8.indels.50bp.genotypes.with_lengths.tsv
```
I need to think more about how to summarize this, but want to finish the mapping first.

# GWA mapping of color and stripe for Hwy154

In addition to all of the comparative alignments, I want to use a series of GWA scans for color pattern (and color) to refine our understanding of the genetics of patter vs color, especially on Hwy154. My plan is to map with multiple genomes, but otherwise follow the same protocol as in the past: [StripeGenetics](https://github.com/zgompert/StripeGenetics). The last analysis used haplotype 2 from cen4280 (VP, green) and haplotype 1 from cen4119 (VP, stripe). I am pretty confident the first of those is a "green" haplotype whereas I now think the striped stick insect is heterozygous and that the haplotype I used is better thought of as "melanic" (which is mostly similar to stripe). My plan is to use the six genomes below (the first two were part of the last study):

| ID | Location | Phenotype | Haplotype | Allele? | 
|---------|-----|---------|:--:|--------|
| cen4280 | VP  | Green  |  2 | green |
| cen4119 | VP  | Stripe  |  1 | melanic |
| cen4119 | VP  | Stripe  |  2 | stripe  |
| 24_0029 | VP  | Green   | 1 | green |
| 24_0038 | VP  | Melanic | 1 | melanic |
| 24_0176 | FH  | Stripe  | 1 | stripe |

The GBS data for mapping are 602 *T. cristinae* from Hwy 154, specifically FHA (see [Comeault et al., 2015](https://www.cell.com/current-biology/fulltext/S0960-9822(15)00661-2)). I am using scripts in `/uufs/chpc.utah.edu/common/home/gompert-group3/data/timema_clines_rw_SV/reads_fha_mapping_sample` and have the raw data copied to `/scratch/general/nfs1/u6000989/fha`

I used `bwa` (version 0.7.19-r1273) for the alignments; the loop here is over files and genomes.

```perl
#!/usr/bin/perl
#
# bwa aln and samse
#


use Parallel::ForkManager;
my $max = 28;
my $pm = Parallel::ForkManager->new($max);

my @genome  = ("/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/t_crist_gs_hap_cen4119/HiRise/Hap2/chroms_final_assembly.fasta.masked",
        "/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0029/Hap1Chr.fasta.masked",
        "/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0176/Hap1Chr.fasta.masked",
        "/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0038/Hap1Chr.fasta.masked");

@ids = ("ref4119h2","ref0029h1","ref0176h1","ref0038h1");

foreach $genome (@genome){
        $id = shift(@ids);
        FILES:
        foreach $fq (@ARGV){
                $pm->start and next FILES; ## fork
                if ($fq =~ m/^(2013[A-Z0-9_]+)/){
                        $ind = $1;
                }
                else {
                        die "Failed to match $file\n";
                }
                system "bwa aln -n 4 -l 20 -k 2 -t 1 -q 10 -f a_$id"."_$ind".".sai $genome $fq\n";
                system "bwa samse -n 1 -r \'\@RG\\tID:fha-"."$ind\\tPL:ILLUMINA\\tLB:fha-"."$ind\\tSM:fha-"."$ind"."\' -f a_$id"."_$ind".".sam $genome a_$id"."_$ind".".sai $fq\n";
                $pm->finish;
        }
}

$pm->wait_all_children;
```

Next, I converted the sam files to bam files and sorted and indexed them. The scripts for this are in `/uufs/chpc.utah.edu/common/home/gompert-group3/data/timema_clines_rw_SV/align_fha_mapping_sample_phased_gus2`. This used `samtools` version 1.16.

```bash
#!/bin/sh
#SBATCH --time=96:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=28
#SBATCH --mem=480000
#SBATCH --account=gompert-kp
#SBATCH --partition=gompert-kp
#SBATCH --qos=gompert-kp
#SBATCH --job-name=sam2bam
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=zach.gompert@usu.edu

module load samtools

cd /scratch/general/nfs1/u6000989/fha
perl /uufs/chpc.utah.edu/common/home/gompert-group3/data/timema_clines_rw_SV/align_fha_mapping_sample_phased_gus2/Sam2BamFork.pl *sam
```
Which runs:

```perl
#!/usr/bin/perl
#
# conver sam to bam, then sort and index 
#


use Parallel::ForkManager;
my $max = 24;
my $pm = Parallel::ForkManager->new($max);

FILES:
foreach $sam (@ARGV){
	$pm->start and next FILES; ## fork
	$sam =~ m/^([A-Za-z0-9_\-]+\.)sam/ or die "failed to match $fq\n";
	$base = $1;
	system "samtools view -b -O BAM -o $base"."bam $sam\n";
    system "samtools sort -O BAM -o $base"."sorted.bam $base"."bam\n";
    system "samtools index -b $base"."sorted.bam\n";
    $pm->finish;
}

$pm->wait_all_children;
```
I then called variants based on each of the four genomes. I am using the program version and command-line options as I did for the other two genomes used in our past analyses and thus the results should be directly comparable: [StripeGenetics](https://github.com/zgompert/StripeGenetics). Using `samtools` (version 1.16) and `bcftools` (version 1.16) I ran:

```bash
#!/bin/sh
#SBATCH --time=96:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=28
#SBATCH --mem=480000
#SBATCH --account=gompert-kp
#SBATCH --partition=gompert-kp
#SBATCH --qos=gompert-kp
#SBATCH --job-name=bcfcall
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=zach.gompert@usu.edu

module load samtools/1.16
module load bcftools/1.16

cd /scratch/general/nfs1/u6000989/fha
perl VarCallFor.pl
```

Which runs,

```perl
#!/usr/bin/perl
#
# variant calling
#


use Parallel::ForkManager;
my $max = 4;
my $pm = Parallel::ForkManager->new($max);

my @genome  = ("/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/t_crist_gs_hap_cen4119/HiRise/Hap2/chroms_final_assembly.fasta.masked",
	"/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0029/Hap1Chr.fasta.masked",
	"/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0176/Hap1Chr.fasta.masked",
	"/uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0038/Hap1Chr.fasta.masked");

@bams = ("ref4119h2","ref0029h1","ref0176h1","ref0038h1");

FILES:
foreach $genome (@genome){
	$bamf = shift(@bams);
	$pm->start and next FILES; ## fork
	system "samtools faidx $genome\n";
	system "bcftools mpileup -b bams_$bamf -C 50 -d 500 -f $genome -q 20 -Q 30 -I -Ou -a DP,AD,ADF,ADR | bcftools call -v -c -p 0.01 -P 0.001 -O v -o tcr_$bamf.vcf\n"; 
	$pm->finish;
}

$pm->wait_all_children;
```

The perl script and results are currently in `/scratch/general/nfs1/u6000989/fha`.

Next, I filtered for coverage, missing, SNP quality and bias scores (see [vcfFilter.pl](vcfFilter.pl)), the results in 171,366 (0029h1), 172,336 (0038h1), 178,753 (0176h1) and 173,706 (4119h2) SNPs, all still in the scratch directory for now.

```perl
#!/usr/bin/perl

use warnings;
use strict;

# this program filters a vcf file based on overall sequence coverage, number of non-reference reads, number of alleles, and reverse orientation reads

# usage vcfFilter.pl infile.vcf
#
# change the marked variables below to adjust settings
#

#### stringency variables, edits as desired
## 602 inds, 2x
my $minCoverage = 1204; # minimum number of sequences; DP
my $minAltRds = 10; # minimum number of sequences with the alternative allele; AC
my $notFixed = 1.0; # removes loci fixed for alt; AF
my $bqrs = 4; # z for base quality rank sum test; BQBZ
my $mqrs = 4; # z for mapping quality rank sum test; MQBZ
my $rprs = 4; # z for read position rank sum test; RPBZ
my $mq = 30; # minimum mapping quality; MQ
my $miss = 120; # maximum number of individuals with no data
##### this set is for GBS
my $d;

my @line;

my $in = shift(@ARGV);
open (IN, $in) or die "Could not read the infile = $in\n";
$in =~ m/^([a-zA-Z_0-9\-]+\.vcf)$/ or die "Failed to match the variant file\n";
open (OUT, "> filtered2x_$1") or die "Could not write the outfile\n";

my $flag = 0;
my $cnt = 0;

while (<IN>){
        chomp;
        $flag = 1;
        if (m/^\#/){ ## header row, always write
                $flag = 1;
        }
        elsif (m/^hap/){ ## this is a sequence line, you migh need to edit this reg. expr.
		#elsif (m/^Sc/){ ## this is a sequence line, you migh need to edit this reg. expr.
                $flag = 1;
                $d = () = (m/\d\/\d:0,0,0:0/g); ## for bcftools call
                if ($d >= $miss){
                        $flag = 0;
                        ##print "fail missing : ";
                }
                if (m/[ACTGN]\,[ACTGN]/){ ## two alternative alleles identified
                        $flag = 0;
                        #print "fail allele : ";
                }
                @line = split(/\s+/,$_);
                if(length($line[3]) > 1 or length($line[4]) > 1){
                        $flag = 0;
                        #print "fail INDEL : ";
                }
                m/DP=(\d+)/ or die "Syntax error, DP not found\n";
                if ($1 < $minCoverage){
                        $flag = 0;
                        #print "fail DP : ";
               }
## bcftools call version

                m/DP4=\d+,\d+,(\d+),(\d+)/ or die "Syntax error DP4 not found\n";
                if(($1 + $2) < $minAltRds){
                        $flag = 0;
                }
                m/AF1*=([0-9\.e\-]+)/ or die "Syntax error, AF not found\n";
                if ($1 == $notFixed){
                        $flag = 0;
                #       print "fail AF : ";
                }
		if(m/BQBZ=([0-9e\-\.]*)/){
			if (abs($1) > $bqrs){
				$flag = 0;
#				print "fail BQRS : ";
			}
		}
		if(m/MQBZ=([0-9e\-\.]*)/){
			if (abs($1) > $mqrs){
				$flag = 0;
#				print "fail MQRS : ";
			}
		}
		if(m/RPBZ=([0-9e\-\.]*)/){
			if (abs($1) > $rprs){
				$flag = 0;
#				print "fail RPRS : ";
			}
		}	
		if(m/MQ=([0-9\.]+)/){
			if ($1 < $mq){
				$flag = 0;
#				print "fail MQ : ";
			}
		}
                else{
                        $flag = 0;
                        print "faile no MQ : ";
                }
                if ($flag == 1){
                        $cnt++; ## this is a good SNV
                }
        }
        else{
                print "Warning, failed to match the chromosome or scaffold name regular expression for this line\n$_\n";
                $flag = 0;
        }
        if ($flag == 1){
                print OUT "$_\n";
        }
}
close (IN);
close (OUT); 
```

## Creating input for progressive cactus

This covers an initial analysis I did using a subset of 24 genomes. I am less convinced now that this is the right approach given the nature of our sampling (population sampling rather than more phylogenetic sampling), but I am leaving the notes here in case I want to come back to this. If so, I need to update it for the full set of 34 genomes.

I converted the aligment file to mfa format using [maftools](https://github.com/dentearl/mafTools/tree/master?tab=readme-ov-file)

```bash
 ~/source/mafTools/bin/mafToFastaStitcher --maf sibeliaz_out/alignment.maf --seqs ch8_combined.fasta --breakpointPenalty 5 --interstitialSequence 20  --outMfa output.mfa
```
Next I used [trimAl](https://trimal.readthedocs.io/en/latest/usage.html) to remove any positions from the alignment with gaps.

```bash
## auto, not used
## trimal -in output.mfa -out clean.mfa -gappyout
## remove positions with any gaps
trimal -in output.mfa -out clean.mfa -gt 1.0
```

- I used castertree topology with caster

```bash
~/../gompert-group5/projects/LycAdmix/Caster/ASTER-Linux/bin/caster-site -i clean.mfa -o cout_tree --thread 24
```

- Finally, I added ML branch lengths to the tree in R, see [AddBlen.R](AddBlen.R).

```R
## adds ml branch lengths to the tree
library(phangorn)
library(ape)

packageVersion("phangorn")
#[1] ‘2.12.1’
packageVersion("ape")
#[1] ‘5.8’

## read tree, just topology, from caster
tre<-read.tree("topo_cout_tree")

## read the alignment and convert to phyDat object
aln<-read.dna("clean.mfa",format="fasta")
alnPh<-phyDat(aln,type="DNA")

## add arbitrary branch lengths as a starting point
treb<-compute.brlen(tre,1)

## compute the initial likelihood and then optimize branch lenghts under JC
## given the topoloty
fit<-pml(tree=treb,data=alnPh)
fit_optimized <- optim.pml(fit, model = "JC", optEdge = TRUE, optGamma = FALSE, optInv = FALSE)

## I might want to increase these slightly so they are overestimates
fit_optimized$tree$edge.length<-fit_optimized$tree$edge.length * 1.5

## write the tree
write.tree(phy=fit_optimized$tree,file="topoB_cout_tree")

## root on refugio and write again
refugio<-fit_optimized$tree$tip.label[9:16]
trr<-root(fit_optimized$tree,outgroup=refugio)
write.tree(phy=trr,file="topoRoot_cout_tree")
```

- Lastly, I used this to make the Cactus infile, I had to manually add the ancestors and fix the Refugio root

```
(((((((t_cris_e_240087h2:0.4426538755,t_cris_h_gs2:0.4582198529):0.07364615261,t_cris_e_240087h1:0.4635711029)AVPS:0.1559547772,(((t_cris_e_240016h2:0.3290234023,t_cris_h_gs1:0.2991242597):0.04056500028,t_cris_e_240039h1:0.4349549599):0.03885041141,(t_cris_e_240038h1:0.292011903,t_cris_e_240038h2:0.3390838267):0.06219885817)AVPM:0.03646449823):0.06323898609,t_cris_e_240039h2:0.4271548927):0.02428566702,(((t_cris_e_240176h1:0.304560471,t_cris_e_240175h1:0.3542393032):0.06988151601,t_cris_e_240175h2:0.2887467482):0.09896247756,t_cris_e_240176h2:0.3692333657)AFHS:0.05223943831):0.032424558,((t_cris_h_gus1:0.2903114095,t_cris_h_gus2:0.4758871493):0.1156325651,t_cris_e_240016h1:0.4679979238)AVPG:0.05056619986)AH154:0.05505660008,(((((t_cris_r_gus2:0.3435745311,t_cris_r_gus1:0.3564212078):0.1041618822,t_cris_e_240073h1:0.3693590572):0.04537837434,t_cris_e_240073h2:0.415594649)ARG:0.07449178421,((t_cris_r_gs2:0.346746946,t_cris_e_240072h1:0.3992755297):0.06593359072,t_cris_r_gs1:0.2781758046)ARS:0.1200039446):0.1166655065,t_cris_e_240072h2)AREF:0.4529215631);

t_cris_e_240016h1 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0016/Hap1Chr.fasta.masked
t_cris_e_240016h2 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0016/Hap2Chr.fasta.masked
t_cris_e_240038h1 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0038/Hap1Chr.fasta.masked
t_cris_e_240038h2 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0038/Hap2Chr.fasta.masked
t_cris_e_240039h1 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0039/Hap1Chr.fasta.masked
t_cris_e_240039h2 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0039/Hap2Chr.fasta.masked
t_cris_e_240072h1 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0072/Hap1Chr.fasta.masked
t_cris_e_240072h2 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0072/Hap2Chr.fasta.masked
t_cris_e_240073h1 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0073/Hap1Chr.fasta.masked
t_cris_e_240073h2 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0073/Hap2Chr.fasta.masked
t_cris_e_240087h1 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0087/Hap1Chr.fasta.masked
t_cris_e_240087h2 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0087/Hap2Chr.fasta.masked
t_cris_e_240175h1 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0175/Hap1Chr.fasta.masked
t_cris_e_240175h2 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0175/Hap2Chr.fasta.masked
t_cris_e_240176h1 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0176/Hap1Chr.fasta.masked
t_cris_e_240176h2 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/edingburgh/24_0176/Hap2Chr.fasta.masked
t_cris_h_gs1 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/t_crist_gs_hap_cen4119/HiRise/Hap1/chroms_final_assembly.fasta.masked
t_cris_h_gs2 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/t_crist_gs_hap_cen4119/HiRise/Hap2/chroms_final_assembly.fasta.masked
t_cris_h_gus1 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/t_crist_gus_hap_cen4280/HiRise/Hap1/chroms_final_assembly.fasta.masked
t_cris_h_gus2 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/t_crist_gus_hap_cen4280/HiRise/Hap2/chroms_final_assembly.fasta.masked
t_cris_r_gs1 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/t_crist_refug_stripe/HiRise/hap1/chroms_final_assembly.fasta.masked
t_cris_r_gs2 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/t_crist_refug_stripe/HiRise/hap2/chroms_final_assembly.fasta.masked
t_cris_r_gus1 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/t_crist_refug_green/HiRise/hap1/chroms_final_assembly.fasta.masked
t_cris_r_gus2 /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/t_crist_refug_green/HiRise/hap2/chroms_final_assembly.fasta.masked
```
```bash
#!/bin/bash 
#SBATCH --time=168:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=96
#SBATCH --mem=524000
#SBATCH --account=gompert
#SBATCH --qos=gompert-grn
#SBATCH --partition=gompert-grn
#SBATCH --job-name=cactus
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=zach.gompert@usu.edu

module load cactus

cd /scratch/general/nfs1/u6000989/cactus

cactus jobStore_Prog /uufs/chpc.utah.edu/common/home/gompert-group4/data/timema/hic_genomes/comp_aligns/chr8haplotypes/ch8_cactus.txt cactusTcrAll8.hal --maxCores 72
```
# Population recombination rate estimation

To better understand the genetics of stripe vs green on Hwy154, I am estimating population recombination rates. I am doing this using 40 (moderately) high-coverage genomes from FHA. I have morph information on these. I am especially interested in how recombination patterns vary across chromosome 8 for subsets of individuals/morphs (I should be able to assign these to color/pattern genotypes with PCA).

My approach (post variant calling and filtering), is to estiamte demographic histories with smc++ and then recombination with pyrho. I have a container install of smc++ and pyrho working form *Lycaeides* analyses. Everything thus far is in: `/scratch/general/nfs1/u6000989/tcr_recomb`

# TE annotation

Also thinking about stripe vs green, I want to annotate TEs for each of our 34 *T. cristinae* genomes. I began by generating a new repeat library using repeatmodeler. I ran this on all the phased *T. cristinae* genomes and merged (via `vsearch`) those results with Victor's old library. I am now running repeatmasker.




