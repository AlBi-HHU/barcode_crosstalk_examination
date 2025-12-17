import pandas as pd

translation = pd.read_csv(
    snakemake.input['contig_mappings'],sep='\t',header=None,names=['Reference','Genome']
).set_index('Reference')

with open(snakemake.input['read_assignment'],'r') as infile, open(snakemake.output['filtered_read_ids'],'w') as outfile:
    for line in infile:
        read_id, assignment = line.split()
        if assignment in translation.index:
            if translation.loc[assignment]['Genome'] != snakemake.params['genome']:
                outfile.write(f'{read_id}\t{translation.loc[assignment]['Genome']}\n')
