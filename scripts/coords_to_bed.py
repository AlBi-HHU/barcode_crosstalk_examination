with open(snakemake.output['regular'],'w') as regfile:
    with open(snakemake.output['mirror'], 'w') as mirfile:

        x = snakemake.wildcards.x
        y = snakemake.wildcards.y

        with open(snakemake.input[0],'r') as infile:
            for line in infile.readlines()[5:]:
                data = line.split()
                #print(data)
                if len(data) == 0:
                    pass
                    #no data / last line
                else:
                    s1,e1,_,s2,e2,_,len1,len2,_,idy,_,lenr,lenq,_,covr,covq,_,x_n,y_n = data

                    #Make sure coordinates are sorted

                    if int(s1) > int(e1):
                        t = s1
                        s1 = e1
                        e1 = t

                    if int(s2) > int(e2):
                        t = s2
                        s2 = e2
                        e2 = t


                    regfile.write(f'{x_n}\t{s1}\t{e1}\n')
                    mirfile.write(f'{y_n}\t{s2}\t{e2}\n')