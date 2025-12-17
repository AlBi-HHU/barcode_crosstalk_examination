import pysam as ps
from collections import defaultdict
import pandas as pd        
        
#Tracks a set of all references a query read was mapped to
references_per_query = defaultdict(set)
flags_per_query = defaultdict(set)

#Parse samplename from filename
samplename = snakemake.wildcards.sample


adapter_barcodes = { #TODO: Could be moved to cfg file
"NB01":	["CACAAAGACACCGACAACTTTCTT",	"AAGAAAGTTGTCGGTGTCTTTGTG"],
"NB02":	["ACAGACGACTACAAACGGAATCGA",	"TCGATTCCGTTTGTAGTCGTCTGT"],
"NB03":	["CCTGGTAACTGGGACACAAGACTC",	"GAGTCTTGTGTCCCAGTTACCAGG"],
"NB04":	["TAGGGAAACACGATAGAATCCGAA",	"TTCGGATTCTATCGTGTTTCCCTA"],
"NB05":	["AAGGTTACACAAACCCTGGACAAG",	"CTTGTCCAGGGTTTGTGTAACCTT"],
"NB06":	["GACTACTTTCTGCCTTTGCGAGAA",	"TTCTCGCAAAGGCAGAAAGTAGTC"],
"NB07":	["AAGGATTCATTCCCACGGTAACAC",	"GTGTTACCGTGGGAATGAATCCTT"],
"NB08":	["ACGTAACTTGGTTTGTTCCCTGAA",	"TTCAGGGAACAAACCAAGTTACGT"],
"NB09":	["AACCAAGACTCGCTGTGCCTAGTT",	"AACTAGGCACAGCGAGTCTTGGTT"],
"NB10":	["GAGAGGACAAAGGTTTCAACGCTT",	"AAGCGTTGAAACCTTTGTCCTCTC"],
"NB11":	["TCCATTCCCTCCGATAGATGAAAC",	"GTTTCATCTATCGGAGGGAATGGA"],
"NB12":	["TCCGATTCTGCTTCTTTCTACCTG",	"CAGGTAGAAAGAAGCAGAATCGGA"],
"NB13":	["AGAACGACTTCCATACTCGTGTGA",	"TCACACGAGTATGGAAGTCGTTCT"],
"NB14":	["AACGAGTCTCTTGGGACCCATAGA",	"TCTATGGGTCCCAAGAGACTCGTT"],
"NB15":	["AGGTCTACCTCGCTAACACCACTG",	"CAGTGGTGTTAGCGAGGTAGACCT"],
"NB16":	["CGTCAACTGACAGTGGTTCGTACT",	"AGTACGAACCACTGTCAGTTGACG"],
"NB17":	["ACCCTCCAGGAAAGTACCTCTGAT",	"ATCAGAGGTACTTTCCTGGAGGGT"],
"NB18":	["CCAAACCCAACAACCTAGATAGGC",	"GCCTATCTAGGTTGTTGGGTTTGG"],
"NB19":	["GTTCCTCGTGCAGTGTCAAGAGAT",	"ATCTCTTGACACTGCACGAGGAAC"],
"NB20":	["TTGCGTCCTGTTACGAGAACTCAT",	"ATGAGTTCTCGTAACAGGACGCAA"],
"NB21":	["GAGCCTCTCATTGTCCGTTCTCTA",	"TAGAGAACGGACAATGAGAGGCTC"],
"NB22":	["ACCACTGCCATGTATCAAAGTACG",	"CGTACTTTGATACATGGCAGTGGT"],
"NB23":	["CTTACTACCCAGTGAACCTCCTCG",	"CGAGGAGGTTCACTGGGTAGTAAG"],
"NB24":	["GCATAGTTCTGCATGATGGGTTAG",	"CTAACCCATCATGCAGAACTATGC"]
}

lengths = {}

mq_flag = f'MQ<{snakemake.config["mapping_mqual"]}'
l_flag = f'Length<{snakemake.config["mapping_minlen"]}'
per_flag = f'Aligned Percentage<{snakemake.config["mapping_minfrac"]}'
nm_flag = f'Non-Matches exceed>{snakemake.config["mapping_NM"]}'
bc_flag = 'Non-Perfect Barcoding'

all_flags = [mq_flag, l_flag, per_flag, nm_flag, bc_flag]

for record in ps.AlignmentFile(snakemake.input['alignment'],'rb'):

    #Check for unmapped
    if record.is_unmapped:
        lengths[record.qname] = record.query_length
        references_per_query[record.qname] = set()
        continue
    
    #Check for secondary (shouldn't happen)
    if record.is_secondary:
        continue
        
    #Check for supplementary
    if record.is_supplementary:
        pass
    else:
        #Primary
        lengths[record.qname] = record.query_length

    #TODO: Move to cfg
    #Cutoff Filter
    if (
        record.mapping_quality < snakemake.config['mapping_mqual']
    ):
        flags_per_query[record.qname].add(mq_flag)
    if (
        record.query_alignment_length < snakemake.config['mapping_minlen']
    ):
        flags_per_query[record.qname].add(l_flag)
    if (
        record.query_alignment_length / record.query_length < snakemake.config['mapping_minfrac']
    ):
         flags_per_query[record.qname].add(per_flag)
    if (
        record.get_cigar_stats()[0][-1] > (record.query_alignment_length*(snakemake.config['mapping_NM']))
    ):
         flags_per_query[record.qname].add(nm_flag)
         
    adapter_seq = adapter_barcodes[snakemake.params.barcode]
    if adapter_seq[0] in record.query_sequence and adapter_seq[1] in record.query_sequence:
        pass
    else:
         flags_per_query[record.qname].add(bc_flag)

    references_per_query[record.qname].add(record.reference_name)

assignment_counts = defaultdict(int)

for query in references_per_query:
    assignment_counts[len(references_per_query[query])] += 1



labeled_reads_tuples = []


with open(snakemake.output['read_assignment_file'],'w') as assignments:
    for query in references_per_query:
        if len(references_per_query[query]) == 0:
            labeled_reads_tuples.append(
                (query,'Unmapped','-',lengths[query])+tuple(f in flags_per_query[query] for f in all_flags)
            )
        elif len(references_per_query[query]) == 1:
            reference = next(iter(references_per_query[query]))
            labeled_reads_tuples.append(
                (query,reference,'-',lengths[query])+tuple(f in flags_per_query[query] for f in all_flags)
            )
            assignments.write(f'{query}\t{reference}\n')
        else:
            all_refs_concat = ' '.join(references_per_query[query])
            labeled_reads_tuples.append(
                (query,'Ambiguous',all_refs_concat,lengths[query])+tuple(f in flags_per_query[query] for f in all_flags)
            )


final_output_table = pd.DataFrame(labeled_reads_tuples,columns=[
    'Query','Reference','Ambiguous References','Length'
]+all_flags)



#final_output_table['QC passed'] = final_output_table.apply( lambda x : x[all_flags].sum() == 0, axis = 1)


final_output_table.groupby(['Reference']+all_flags+['Ambiguous References']).agg({'Query' : 'nunique' , 'Length' : 'mean'}).reset_index().to_csv(snakemake.output['table'],index=False)

