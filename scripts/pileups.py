import pysam
import pandas as pd

binsize = 1000

PRIMARY_FILTER = 0x100 | 0x800


data = []    

alignment = pysam.AlignmentFile(snakemake.input['alignment'])
sample = snakemake.input['alignment'].split('/')[-1].split('.')[0]

for reference, length in zip(alignment.references, alignment.lengths):
    for pileupcolumn in alignment.pileup(reference, 0, length, flag_filter=PRIMARY_FILTER):
        data.append(
            (
                sample,
                reference,
                pileupcolumn.reference_pos,
                pileupcolumn.get_num_aligned()
            )
        )

data = pd.DataFrame(data,columns=['Sample','Contig','Pos','Reads'])
data['Bin'] = (data['Pos'] // binsize) * binsize
data = data.groupby(['Sample','Contig', 'Bin'])['Reads'].mean().reset_index()
data.to_csv(snakemake.output['pileup'])

