
with open(snakemake.output['table'],'w') as outfile:
    for f in snakemake.input:
        ref_id = f.split('/')[-1].split('.')[0]
        with open(f,'r') as reffile:
            for line in reffile:
                if line.startswith('>'):
                    contig_id = line[1:].split()[0]
                    outfile.write(f'{contig_id}\t{ref_id}\n')

