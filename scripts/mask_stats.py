import os

with open(snakemake.input['mask'],'r') as maskfile:
    with open(snakemake.input['ref'],'r') as reffile:
        sequence = ''
        for line in reffile:
            line = line.strip()  # Remove any leading/trailing whitespace
            if not line.startswith('>'):  # Skip the header line (starting with '>')
                sequence += line  # Append the sequence lines together
        total = len(sequence)
    cov = 0
    for line in maskfile:
        c,s,e = line.split()
        cov += (int(e)-int(s))
    with open(snakemake.output[0],'w') as outfile:
        outfile.write(f'{cov}\t{total}\t{cov/total}')