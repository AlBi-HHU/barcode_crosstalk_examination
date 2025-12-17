import pandas as pd

refs = ['ecoli','sepid','pmira','abaum']

samples = pd.read_csv("samples.tsv",sep='\t', dtype={'samplename': str,'barcode':str}).set_index('samplename', drop=False)

genome_sizes = {
	'ecoli': '4.6M',
	'pmira'	:'4M',
	'sepid'	:'2.6M',
	'abaum'	:'4M'
}


configfile: "config.yaml"


input_list = [
	f'output/atcc/{s}.summary.csv' for s in samples.index
]


rule all:
    input:
        input_list

rule nucmer:
    input:
        'references/{database}/{x}.fa',
        'references/{database}/{y}.fa'
    output:
        'tmp/nucmer_alignment/{database}/{x}_{y}.delta'
    conda:
        'envs/mummer.yaml'
    shell:
        'nucmer -p tmp/nucmer_alignment/{wildcards.database}/{wildcards.x}_{wildcards.y} {input}'

rule nucmer_to_coords:
    input:
        'tmp/nucmer_alignment/{database}/{x}_{y}.delta'
    output:
        'tmp/nucmer_alignment/{database}/{x}_{y}.coords'
    conda:
        'envs/mummer.yaml'
    shell:
        'show-coords -rcl {input} > {output}'


rule coords_to_bed:
    input:
        'tmp/nucmer_alignment/{database}/{x}_{y}.coords'
    output:
        regular = 'tmp/nucmer_alignment/{database}/{x}_{y}.bed',
        mirror = 'tmp/nucmer_alignment/{database}/{y}_{x}.bed'
    script:
        'scripts/coords_to_bed.py'

rule get_combined_mask:
    input:
        lambda wildcards : expand('tmp/nucmer_alignment/{{database}}/{{x}}_{y}.bed',y=[r for r in refs if r != wildcards.x])
    output:
        'tmp/{database}/{x}_mask.bed'
    conda:
        'envs/bedtools.yaml'
    shell:
        'cat {input} | sort -k1,1 -k2,2n | bedtools merge -i - > {output}'

rule mask_stats:
    input:
        mask = 'tmp/{database}/{x}_mask.bed',
        ref = 'references/{database}/{x}.fa'
    output:
        'output/{database}/{x}_mask.stats'
    script:
        'scripts/mask_stats.py'

rule clean_fasta:
    input:
        mask = 'tmp/{database}/{x}_mask.bed',
        ref = 'references/{database}/{x}.fa'
    output:
        'tmp/{database}/{x}_mask.fa'
    conda:
        'envs/bedtools.yaml'
    shell:
        'bedtools maskfasta -fi {input.ref} -bed {input.mask} -fo {output}'

rule extract_mask_fasta:
    input:
        mask = 'tmp/{database}/{x}_mask.bed',
        ref = 'references/{database}/{x}.fa'
    output:
        'tmp/{database}/{x}_mask_seqs.fa'
    conda:
        'envs/bedtools.yaml'
    shell:
        'bedtools getfasta -fi {input.ref} -bed {input.mask} | sed "s/^>/>masked_region_/" > {output}'

rule get_minimap_db:
    input:
        expand('tmp/{{database}}/{x}_mask.fa',x=refs)+expand('tmp/{{database}}/{x}_mask_seqs.fa',x=refs)
    output:
        'tmp/{database}_minimap.mmi'
    conda:
        'envs/minimap2.yaml'
    shell:
        'minimap2 -d {output} <(cat {input})'



def get_directory(wildcards):
    row = samples.loc[wildcards.sample]
    return 'samples/'+row.file+'/barcode'+str(row.barcode).zfill(2)


rule concat_fastq:
    input:
        sample= lambda wildcards: get_directory(wildcards)
    output:
        'tmp/{sample}.fq.gz'
    shell:
        'cat {input.sample}/*.fastq.gz > {output}'

rule align:
    input:
        db = ancient('tmp/{database}_minimap.mmi'),
        sample = 'tmp/{sample}.fq.gz'
    params:
        prefix = lambda wildcards : 'tmp_'+wildcards.sample+'_'+wildcards.database
    output:
        'tmp/alignments/{database}/{sample}.bam'
    conda:
        'envs/minimap2.yaml'
    shell:
        'minimap2 -x map-ont -a -t 8 --secondary=no --split-prefix {params.prefix} {input.db} {input.sample} | samtools view -b > {output}'

rule align_barcodes:
    input:
        db = 'tmp/{database}_minimap.mmi',
        barcodes = 'references/barcodes.fa'
    params:
        prefix = lambda wildcards : 'tmp_barcodes_'+wildcards.database
    output:
        'tmp/alignments/{database}/barcodes.sam'
    conda:
        'envs/minimap2.yaml'
    shell:
        'minimap2 -x map-ont -a -t 8 --secondary=no --split-prefix {params.prefix} {input.db} {input.barcodes} | samtools view > {output}'


rule evaluate_alignments:
    input:
        alignment = 'tmp/alignments/{database}/{sample}.bam'
    output:
        table = 'output/{database}/{sample}.summary.csv',
        read_assignment_file = 'output/{database}/{sample}.read_assignment_file.csv'
    params:
    	barcode = lambda wildcards : 'NB'+str(samples.loc[wildcards.sample]['barcode']).zfill(2)
    conda:
        'envs/pysam.yaml'
    script:
        'scripts/summarize_alignments.py'
        
rule extract_misassigned_read_ids:
    input:
        read_assignment = 'output/{database}/{sample}.read_assignment_file.csv',
        contig_mappings = 'tmp/{database}/contig_mappings.tsv'
    output:
        filtered_read_ids = 'output/{database}/{sample}.filtered_read_ids.csv'
    params:
    	genome = lambda wildcards : samples.loc[wildcards.sample]['genome']
    script:
        'scripts/extract_misassignments.py'
        
rule filter_misassigned_alignments:
    input:
        alignment = 'tmp/alignments/{database}/{sample}.bam',
        filtered_read_ids = 'output/{database}/{sample}.filtered_read_ids.csv'
    output:
        alignment = 'tmp/alignments/{database}/{sample}.misassigned.sam'
    conda:
        'envs/samtools.yaml'
    shell:
        'samtools view --qname-file {input.filtered_read_ids} {input.alignment}  > {output.alignment}'
        
rule get_filtered_alignments:
    input:
        stream = 'output/{database}/{sample}.stream'   ,
        alignment = 'tmp/alignments/{database}/{sample}.bam'
    output:
        filtered = 'tmp/alignments/{database}/{sample}.sorted.bam'
    conda:
        'envs/samtools.yaml'
    shell:
        "awk -F'\t' '$2 != \"Unmapped\" && $2 != \"Ambiguous\" && $2 != \"QC failed\" {{print $1}}' {input.stream} | "
        "samtools view -b -N /dev/stdin {input.alignment} | samtools sort -o {output.filtered}"

rule index_filtered_alignments:
    input:
        'tmp/alignments/{database}/{sample}.sorted.bam'        
    output:
        'tmp/alignments/{database}/{sample}.sorted.bam.bai'
    conda:
        'envs/samtools.yaml'
    shell:
        'samtools index {input}'

rule get_contig_mappings:
    input:
        expand('references/{{database}}/{ref}.fa' ,ref=refs)
    output:
        table = 'tmp/{database}/contig_mappings.tsv'
    script:
        'scripts/get_contigs.py'

def get_samples(wc):
    ret = []
    for idx, row in samples.iterrows():
        if row['genome'] == wc.genome:
            ret.append(f'tmp/{idx}.fq.gz')
    return ret

rule concat_samples_per_ref:
    input:
        get_samples
    output:
        temp('tmp/samples_per_ref/{genome}.fq.gz')
    shell:
        'cat {input} > {output}'

def get_genome_size(wc):
    #Step 1: Get Genome matching sample
    return genome_sizes[wc.genome]
    
