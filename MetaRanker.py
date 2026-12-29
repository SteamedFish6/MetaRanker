#MetaRanker v0.2
#Author: Zhenyu Guo

## What's new in MetaRanker v0.2:
## MetaRanker now can be used as
# - contigs scanner: `--mode contigs-only`, output includes ARG/MGE/VF identification result, and CoocurScore
# - reads ARG/MGE/VF quantification tool: `--mode reads-only`, output includes ARG/MGE/VF abundance, and RiskModule
## Added CoocurScore calculation method `distance`, for considering the distance between diferent type of REs in each contig
## Added Samtools parameter (samtools view -q 1 -f 2) to retain uniquely mapped and correctly aligned reads
## Updated ARG/MGE/VF key storage formar and output format
## Updated database sequence and metadata, added ICE-type MGEs from ICEberg(https://tool2-mml.sjtu.edu.cn/ICEberg3/)
## Third-party software path can be set below


import os
import time
import subprocess
import gzip
import argparse
import numpy as np
import pandas as pd
from Bio import SeqIO

## Requirements for shell:
# - blastn
# - cd-hit
# - bwa
# - minimap2 #for long reads
# - samtools
# - pigz #accelerate parsing gzipped fastq file

BLASTN = "blastn" #/path/to/bin/blastn
MAKEBLASTDB = "makeblastdb" #/path/to/bin/makeblastdb
CDHIT = "cd-hit" #/path/to/cd-hit
BWA = "bwa" #/path/to/bwa
MINIMAP2 = "minimap2" #/path/to/minimap2
SAMTOOLS = "samtools" #/path/to/samtools
PIGZ = "pigz" #/path/to/bin/pigz
AWK = "awk"
CAT = "cat"

def _getRankerArgs():
    parser = argparse.ArgumentParser(description='''MetaRanker v0.2''')
    parser.add_argument("--mode", type=str, help="[Str] select a mode: `default`(both contigs and reads), `reads-only` or `contigs-only`", default='default')
    
    parser.add_argument('-c', "--contigs", type=str, help="[File] name of input contigs file in fasta format", default=None)
    parser.add_argument('-r', "--reads1", type=str, help="[File] name of input reads_1/reads_se file in fastq(.gz) format", default=None)
    parser.add_argument('-R', "--reads2", type=str, help="[File] name of input reads_2 file in fastq(.gz) format, required for pair-ended reads", default=None)
    parser.add_argument('-o', "--output", type=str, help="[Dir] directory of output results", required=True)
    parser.add_argument("--nanopore", action='store_true', help="[Flag] process nanopore reads")
    parser.add_argument("--pacbio", action='store_true', help="[Flag] process pacbio reads")
    
    parser.add_argument("--minnum", type=int, help="[Int] stop running pipeline if input contigs fewer than setting threshold (default: 1)", default=1)
    parser.add_argument("--minlen", type=int, help="[Int] discard input contigs shorter than setting threshold (default: 500)", default=500)
    parser.add_argument("--no_rename_contigs", action='store_true', help="[Flag] do not rename contigs names with contigs file name")
    
    parser.add_argument("--database", type=str, help="[Dir] specify a directory of database", default=None)
    parser.add_argument("--blast_evalue", type=float, help="[Float] evalue of blastn (default: 0.0001)", default=0.0001)
    parser.add_argument("--blast_identity", type=float, help="[Float] minimum identity of blastn (default: 0.85)", default=0.85)
    parser.add_argument("--blast_cover_len", type=int, help="[Int] minimum cover length of blastn (default: 75)", default=75)
    parser.add_argument("--cdhit_identity", type=float, help="[Float] minimum identity of cd-hit (default: 0.85)", default=0.85)
    
    parser.add_argument("--coocur_method", type=str, help="[Str] select a CoocurScore calculation method: `distance`(calculate REs distance in contig) or `count`(count REs number in each contig)", default='distance')
    parser.add_argument("--coocur_dist_w", type=float, help="[Float] weight of CoocurScore calculation method `distance` (default: 0.1)", default=0.1)
    parser.add_argument("--coocur_dist_b", type=float, help="[Float] bias of CoocurScore calculation method `distance` (default: 10000.0)", default=10000.0)
    parser.add_argument("--weight", nargs=3, type=float, help="[Float Float Float] weight of ARG, MGE, VF database (default: 50000 10000 20000)", default=[5e4, 1e4, 2e4])
    
    parser.add_argument("--included_re_in_contig", type=str, help="[Str] include specific RE category/categories in dumped high-risk contigs (comma seperated) (default: ARG,MGE,VF)", default="ARG,MGE,VF")
    parser.add_argument("--min_re_in_contig", type=int, help="[Int] minimal number of RE category in each dumped high-risk contig selected from all contigs (default: 2)", default=2)
    
    parser.add_argument('-t', "--threads", type=int, help="[Int] number of threads for BLAST, CD-HIT, BWA, minimap2 and samtools (default: 16)", default=16)
    parser.add_argument("--force", action='store_true', help="[Flag] force to cover existing output files of BLAST, CD-HIT, BWA, minimap2 and samtools")
    
    parser.add_argument("--version", action='version', version="MetaRanker_v0.2")
    
    return parser.parse_args()


class Sample:
    def __init__(self, contigs_fname: str, dbpath: str, dblist: list, reads_fname1: str, reads_fname2: str='', is_long_reads=False, reads_type="illumina", mode="default"):
        self.contigs_fname = contigs_fname
        self.dbpath = dbpath
        self.dblist = dblist
        self.reads_fname1 = reads_fname1
        self.reads_fname2 = reads_fname2
        self.is_long_reads = is_long_reads
        self.reads_type = reads_type
        self.mode = mode
        
        self.name_tag = os.path.basename(contigs_fname).rsplit('.', 1)[0]
        self.seqname_tag = os.path.basename(contigs_fname).rsplit('.', 1)[0].replace('#', '_').replace('|', '_')
        self.blastmethod = "blastn"
        self.M8_fdict = {} #key: db, value: M8_fname
        self.REseq_fdict = {} #key: db, value: RiskElements.fa
        self.depth_fdict = {} #key: db, value: depth.tsv
        self.rank_fname = None
        # self.extract_fname = None
        
        self.ncontig = 0
        self.total_reads_num = 0
        self.total_reads_bases = 0
        self.REbases_ddict = {} #key: db, value: dict REseqs base num
    
    def SeqPreprocess(self, outpath: str, minlen=0, is_rename_contigs=False) -> None:
        printTime()
        if self.mode in ("default", "reads-only"):
            print("Checking input fastq reads and/or contigs fasta file...")
            total_reads_num1, total_reads_bases1 = countFastqReads_Bases_pigzAWK(self.reads_fname1, is_gzipped=checkGZipped(self.reads_fname1))
            if self.reads_fname2 != '':
                total_reads_num2, total_reads_bases2 = countFastqReads_Bases_pigzAWK(self.reads_fname2, is_gzipped=checkGZipped(self.reads_fname2))
            else:
                total_reads_num2, total_reads_bases2 = 0, 0
            self.total_reads_num = total_reads_num1 + total_reads_num2
            self.total_reads_bases = total_reads_bases1 + total_reads_bases2
            print("{} reads, {} bases found in {} {}".format(self.total_reads_num, self.total_reads_bases, self.reads_fname1, self.reads_fname2))
            if self.total_reads_num == 0 or self.total_reads_bases == 0:
                print("Reads file is empty or broken.")
                exit(1)
        
        if self.mode in ("default", "contigs-only"):
            record_dict = readFastaFile(self.contigs_fname, to_which='dict')
            if minlen <= 0:
                ncontig = len(record_dict)
                print("{} sequences found in {}".format(ncontig, self.contigs_fname))
                if is_rename_contigs:
                    outname = os.path.join(outpath, "rename_{}".format(minlen, os.path.basename(self.contigs_fname)))
                    record_dict = renameFastaSeqs(record_dict, self.seqname_tag)
                    writeFastaFromDict(record_dict, outname)
                    self.contigs_fname = outname
            else:
                new_record_dict = {}
                for seqname in record_dict:
                    seq = record_dict[seqname]
                    if len(seq) >= minlen:
                        new_record_dict[seqname] = seq
                if is_rename_contigs:
                    new_record_dict = renameFastaSeqs(new_record_dict, self.seqname_tag)
                    outname = os.path.join(outpath, "rename_filter{}_{}".format(minlen, os.path.basename(self.contigs_fname)))
                else:
                    outname = os.path.join(outpath, "filter{}_{}".format(minlen, os.path.basename(self.contigs_fname)))
                # SeqIO.write(new_record_list, outname, "fasta")
                writeFastaFromDict(new_record_dict, outname)
                print("{} was filtered by >= {} nt, new fasta is {}".format(self.contigs_fname, minlen, outname))
                self.contigs_fname = outname
                ncontig = len(new_record_dict)
                print("{} sequences found in {}".format(ncontig, self.contigs_fname))
            self.ncontig = ncontig
            if self.ncontig == 0:
                print("Contigs file is empty or broken.")
                exit(1)
    
    def Blast(self, outpath: str, is_cover_old=False) -> None:
        if self.mode == "reads-only":
            print("Blast() is not suitable with --mode 'reads-only'")
        else:
            PrepareBlastDB(self.dbpath, self.dblist, is_cover=is_cover_old)
            for dbname in self.dblist:
                printTime()
                db_fname = os.path.join(self.dbpath, "{}.fasta".format(dbname))
                print("Processing {}: {}, in db {}".format(self.blastmethod, self.contigs_fname, dbname))
                tmp_outname = os.path.join(outpath, "tmp_{}_{}_{}.tsv".format(self.blastmethod, self.name_tag, dbname))
                outname = os.path.join(outpath, "out_{}_{}_{}.tsv".format(self.blastmethod, self.name_tag, dbname))
                is_rename = checkCallCMD("{} -task {} -query {} -db {} -out {} -outfmt \"6\" -evalue {} -perc_identity {} -num_threads {}".format(BLASTN, self.blastmethod, self.contigs_fname, db_fname, tmp_outname, BLAST_EVALUE, PERC_IDENTITY, NUM_THREAD), outname, is_cover_old=is_cover_old)
                if is_rename:
                    if is_cover_old and os.path.exists(outname):
                        os.remove(outname)
                    os.rename(tmp_outname, outname)
                self.M8_fdict[dbname] = outname
    
    def M8Preprocess(self, outpath: str, is_pos_max=False, is_group_max=False, criteria: str=None, sortby='score', noncross_len=75) -> None:
        printTime()
        if self.mode == "reads-only":
            print("M8Preprocess() is not suitable with --mode 'reads-only'")
        else:
            print("Handling BLAST result...")
            column_index = ['query_ID', 'target_ID', 'identity', 'cover_len', 'not_match', 'gap', 'start_query', 'end_query', 'start_target', 'end_target', 'evalue', 'score']
            for dbname in self.dblist:
                M8_fname = self.M8_fdict[dbname]
                
                ##FilterM8
                sheet = pd.read_csv(M8_fname, sep='\t', header=None, names=column_index)
                outname = os.path.join(outpath, "sfa_"+os.path.basename(M8_fname))
                if criteria != None:
                    sheet = sheet.query(criteria)
                sheet = sheet.sort_values(by=sortby, ascending=False)
                
                if is_group_max == True: #sort, ascending=False, from first row, reserve query_ID first time meets
                    outname = os.path.join(outpath, "sfg_"+os.path.basename(M8_fname))
                    groupmax_name_dict = {}
                    for i in sheet.index:
                        row = sheet.loc[i]
                        groupmax_name = row['query_ID']
                        if groupmax_name not in groupmax_name_dict:
                            groupmax_name_dict[groupmax_name] = i
                    sheet = sheet.loc[list(groupmax_name_dict.values())]
                
                elif is_pos_max == True: #remove duplicate query_ID by start_pos & end_pos
                    outname = os.path.join(outpath, "sfp_"+os.path.basename(M8_fname))
                    newsheet = pd.DataFrame(columns=column_index)
                    all_contigs = sheet['query_ID'].unique()
                    for contig_ID in all_contigs:
                        contig_df = sheet[sheet['query_ID']==contig_ID]
                        ##check row dimension by shape
                        if contig_df.shape[0] == 1:
                            newsheet.loc[contig_df.index[0]] = contig_df.iloc[0]
                        else: #record mimimun & maximum position as covered range
                            contig_df = contig_df.sort_values(by=sortby, ascending=False)
                            newsheet.loc[contig_df.index[0]] = contig_df.iloc[0]
                            s1, e1 = sorted((contig_df.iloc[0]['start_query'], contig_df.iloc[0]['end_query']))
                            for i in contig_df.index[1:]:
                                contig_row = contig_df.loc[i]
                                s2, e2 = sorted((contig_row['start_query'], contig_row['end_query']))
                                if s1 - s2 >= noncross_len:
                                    newsheet.loc[i] = contig_row
                                    s1 = s2
                                elif e2 - e1 >= noncross_len:
                                    newsheet.loc[i] = contig_row
                                    e1 = e2
                    sheet = newsheet
                
                sheet.to_csv(outname, index=False, sep='\t')
                self.M8_fdict[dbname] = outname
    
    def PickRESeqs(self, output_dir: str):
        printTime()
        if self.mode == "reads-only":
            print("PickRESeqs() is incompatible with --mode 'reads-only'")
        else:
            print("Picking Risk Elements from Contigs...")
            raw_fasta_dict = readFastaFile(self.contigs_fname, to_which='dict')
            
            for dbname in self.dblist:
                M8file = self.M8_fdict[dbname]
                sheet = pd.read_csv(M8file, sep='\t')
                new_fasta_dict = {}
                for i in range(len(sheet.index)):
                    contig_ID = sheet.loc[sheet.index[i], 'query_ID']
                    target_ID = sheet.loc[sheet.index[i], 'target_ID']
                    start_pos, end_pos = sorted((sheet.loc[sheet.index[i], 'start_query'], sheet.loc[sheet.index[i], 'end_query']))
                    seq = raw_fasta_dict[contig_ID]
                    new_seq_name = "{}##{}##{}##{}".format(contig_ID, target_ID, start_pos, end_pos)
                    ##cut sequence by M8 start_pos & end_pos
                    new_fasta_dict[new_seq_name] = seq[start_pos-1: end_pos]
                out_fasta_fname = os.path.join(output_dir, "{}.{}.fa".format(self.name_tag, dbname))
                writeFastaFromDict(new_fasta_dict, out_fasta_fname)
                self.REseq_fdict[dbname] = out_fasta_fname
    
    def Cdhit(self, output_dir: str, is_cover_old=False):
        printTime()
        if self.mode in ("reads-only", "contigs-only"):
            print("Cdhit() is only suitable with --mode 'default'")
        else:
            print("Processing CD-HIT...")
            for dbname in self.dblist:
                REseq_fname = self.REseq_fdict[dbname]
                tmp_cdhit_REseq_fname = os.path.join(output_dir, "tmp_{}.{}.cdhit.fa".format(self.name_tag, dbname))
                cdhit_REseq_fname = os.path.join(output_dir, "{}.{}.cdhit.fa".format(self.name_tag, dbname))
                is_rename = checkCallCMD("{} -i {} -o {} -c {} -aS {} -n 5 -d 0 -g 1 -M 0 -T {}".format(CDHIT, REseq_fname, tmp_cdhit_REseq_fname, CDHIT_IDENTITY, CDHIT_IDENTITY, NUM_THREAD), cdhit_REseq_fname, is_cover_old=is_cover_old)
                if is_rename:
                    if is_cover_old and os.path.exists(cdhit_REseq_fname):
                        os.remove(cdhit_REseq_fname)
                    os.rename(tmp_cdhit_REseq_fname, cdhit_REseq_fname)
                self.REseq_fdict[dbname] = cdhit_REseq_fname
    
    def GetDepth(self, output_dir: str, is_cover_old=False):
        if self.mode == "contigs-only":
            print("GetDepth() is incompatible with --mode 'contigs-only'")
        else:
            for dbname in self.dblist:
                if self.mode == "default":
                    cdhit_REseq_fname = self.REseq_fdict[dbname]
                else:
                    cdhit_REseq_fname = os.path.join(self.dbpath, "{}.fasta".format(dbname))
                self.REbases_ddict[dbname] = countFastaBases(cdhit_REseq_fname)
                
                tmp_bam_fname = os.path.join(output_dir, "tmp_{}.{}.bam".format(self.name_tag, dbname))
                tmp_depth_fname = os.path.join(output_dir, "tmp_{}.{}.depth.tsv".format(self.name_tag, dbname))
                bam_fname = os.path.join(output_dir, "{}.{}.bam".format(self.name_tag, dbname))
                depth_fname = os.path.join(output_dir, "{}.{}.depth.tsv".format(self.name_tag, dbname))
                if self.reads_type not in ("nanopore", "pacbio"):
                    try:
                        if self.mode == "default":
                            checkCallCMD("{} index {}".format(BWA, cdhit_REseq_fname), depth_fname, is_cover_old=is_cover_old)
                        else:
                            PrepareBwaIndex(self.dbpath, self.dblist, is_cover=is_cover_old)
                        #cmd1 = "{} mem -t {} -v 0 {} {} {} | {} view -bS --threads {} | {} sort --threads {} -o {}".format(BWA, NUM_THREAD, cdhit_REseq_fname, self.reads_fname1, self.reads_fname2, SAMTOOLS, NUM_THREAD, SAMTOOLS, NUM_THREAD, tmp_bam_fname)
                        cmd1 = "{} mem -t {} -v 0 {} {} {} | {} view -bS -q 1 -f 2 --threads {} | {} sort --threads {} -o {}".format(BWA, NUM_THREAD, cdhit_REseq_fname, self.reads_fname1, self.reads_fname2, SAMTOOLS, NUM_THREAD, SAMTOOLS, NUM_THREAD, tmp_bam_fname)
                        #samtools view -q 1 -f 2
                        printTime()
                        print("Processing BWA, {} against {} {}".format(cdhit_REseq_fname, self.reads_fname1, self.reads_fname2))
                        is_rename = checkCallCMD(cmd1, depth_fname, is_cover_old=is_cover_old)
                        if is_rename:
                            if is_cover_old and os.path.exists(bam_fname):
                                os.remove(bam_fname)
                            os.rename(tmp_bam_fname, bam_fname)
                        else:
                            if os.path.exists(tmp_bam_fname):
                                os.remove(tmp_bam_fname)
                        checkCallCMD("{} index {}".format(SAMTOOLS, bam_fname), depth_fname, is_cover_old=is_cover_old)
                        cmd2 = "{} depth -a {} | ".format(SAMTOOLS, bam_fname) + AWK + r''' 'BEGIN {OFS="\t"} {sum[$1]+=$3; count[$1]++} END {for (gene in sum) print gene, sum[gene]/count[gene]}' ''' + "> {}".format(tmp_depth_fname)
                        printTime()
                        print("Processing samtools depth, in: {}".format(bam_fname))
                        is_rename = checkCallCMD(cmd2, depth_fname, is_cover_old=is_cover_old)
                        if is_rename:
                            if is_cover_old and os.path.exists(depth_fname):
                                os.remove(depth_fname)
                            os.rename(tmp_depth_fname, depth_fname)
                        else:
                            if os.path.exists(tmp_depth_fname):
                                os.remove(tmp_depth_fname)
                    except:
                        print("Failed to calculate depth.")
                        depth_fname = None
                    else:
                        # os.remove(cdhit_REseq_fname+'.clstr')
                        if os.path.exists(cdhit_REseq_fname+'.amb'):
                            os.remove(cdhit_REseq_fname+'.amb')
                            os.remove(cdhit_REseq_fname+'.ann')
                            os.remove(cdhit_REseq_fname+'.bwt')
                            os.remove(cdhit_REseq_fname+'.pac')
                            os.remove(cdhit_REseq_fname+'.sa')
                        if os.path.exists(bam_fname):
                            os.remove(bam_fname)
                            os.remove(bam_fname+'.bai')
                else:
                    try:
                        if self.reads_type == 'nanopore':
                            map_option = 'map-ont'
                        elif self.reads_type == 'pacbio':
                            map_option = 'map-pb'
                        #cmd1 = "{} -ax {} -t {} {} {} | {} view -bS --threads {} | {} sort --threads {} -o {}".format(MINIMAP2, map_option, NUM_THREAD, cdhit_REseq_fname, self.reads_fname1, SAMTOOLS, NUM_THREAD, SAMTOOLS, NUM_THREAD, tmp_bam_fname)
                        cmd1 = "{} -ax {} -t {} {} {} | {} view -bS -q 1 -f 2 --threads {} | {} sort --threads {} -o {}".format(MINIMAP2, map_option, NUM_THREAD, cdhit_REseq_fname, self.reads_fname1, SAMTOOLS, NUM_THREAD, SAMTOOLS, NUM_THREAD, tmp_bam_fname)
                        #samtools view -q 1 -f 2
                        printTime()
                        print("Processing minimap2, {} against {}".format(cdhit_REseq_fname, self.reads_fname1))
                        is_rename = checkCallCMD(cmd1, depth_fname, is_cover_old=is_cover_old)
                        if is_rename:
                            if is_cover_old and os.path.exists(bam_fname):
                                os.remove(bam_fname)
                            os.rename(tmp_bam_fname, bam_fname)
                        else:
                            if os.path.exists(tmp_bam_fname):
                                os.remove(tmp_bam_fname)
                        checkCallCMD("{} index {}".format(SAMTOOLS, bam_fname), depth_fname, is_cover_old=is_cover_old)
                        cmd2 = "{} depth -a {} | ".format(SAMTOOLS, bam_fname) + AWK + r''' 'BEGIN {OFS="\t"} {sum[$1]+=$3; count[$1]++} END {for (gene in sum) print gene, sum[gene]/count[gene]}' ''' + "> {}".format(tmp_depth_fname)
                        printTime()
                        print("Processing samtools depth, in: {}".format(bam_fname))
                        is_rename = checkCallCMD(cmd2, depth_fname, is_cover_old=is_cover_old)
                        if is_rename:
                            if is_cover_old and os.path.exists(depth_fname):
                                os.remove(depth_fname)
                            os.rename(tmp_depth_fname, depth_fname)
                        else:
                            if os.path.exists(tmp_depth_fname):
                                os.remove(tmp_depth_fname)
                    except:
                        print("Failed to calculate depth.")
                        depth_fname = None
                    else:
                        if os.path.exists(bam_fname):
                            os.remove(bam_fname)
                            os.remove(bam_fname+'.bai')
                self.depth_fdict[dbname] = depth_fname
    
    def RankRisk(self, outpath: str, weight_dict: dict=None, coocur_method: str=None, coocur_dist_w=0.1, coocur_dist_b=10000.0) -> None:
        printTime()
        print("Generating risk rank result...")
        if self.mode in ("default", "contigs-only"):
            ##Risk_df is built with M8 files, to calculate coocur_score
            Qdb_dict_all = {}
            query_ID_all = {}
            for dbname in self.dblist:
                M8file = self.M8_fdict[dbname]
                sheet = pd.read_csv(M8file, sep='\t')
                Qdb_dict = {}
                for i in range(len(sheet.index)):
                    line = sheet.loc[i]
                    query_ID =  line['query_ID']
                    start_end = sorted((line['start_query'], line['end_query']))
                    query_ID_all[query_ID] = 1
                    if query_ID not in Qdb_dict:
                        Qdb_dict[query_ID] = [start_end]
                    else:
                        Qdb_dict[query_ID].append(start_end)
                Qdb_dict_all[dbname] = Qdb_dict
            
            Risk_df = pd.DataFrame(columns=self.dblist, index=list(query_ID_all.keys()))
            Risk_df.index.name = 'query_ID'
            for dbname in Qdb_dict_all:
                Qdb_dict = Qdb_dict_all[dbname]
                Qdb_dict_count = {query_ID: len(Qdb_dict[query_ID]) for query_ID in Qdb_dict}
                Risk_df[dbname] = pd.Series(Qdb_dict_count)
            
            if coocur_method == "count":
                pass
            else: #coocur_method == "distance"
                Risk_df_dist = pd.DataFrame(0.0, columns=self.dblist, index=list(query_ID_all.keys()))
                Risk_df_dist.index.name = 'query_ID'
                for dbname in self.dblist:
                    Risk_df1 = Risk_df[Risk_df[dbname] > 0]
                    for dbname2 in self.dblist:
                        if dbname != dbname2:
                            Risk_df2 = Risk_df1[Risk_df1[dbname2] > 0]
                            for query_ID in Risk_df2.index:
                                start_end_ls1 = Qdb_dict_all[dbname][query_ID]
                                start_end_ls2 = Qdb_dict_all[dbname2][query_ID]
                                for s1, e1 in start_end_ls1:
                                    for s2, e2 in start_end_ls2:
                                        if e1 < s2:
                                            dist = s2 - e1
                                        elif e2 < s1:
                                            dist = s1 - e2
                                        else:
                                            dist = 0
                                        dist_weight = 1 - (1 / (1 + np.exp(-(coocur_dist_w * dist - coocur_dist_b))))
                                        ## 1 - sigmoid(dist), sigmoid(x) = 1 / (1 + np.exp(-(wx+b))), w=0.1, b=-10000
                                        Risk_df_dist.loc[query_ID, dbname] += dist_weight
            
            if not Risk_df.empty:
                Risk_df = Risk_df.astype(np.float64)
                Risk_df.fillna(0.0, inplace=True)
                if coocur_method == "count":
                    coocur_score = np.sum(Risk_df.values) / Risk_df.shape[0] ## n_RE / n_contig
                else: #coocur_method == "distance"
                    coocur_score = (np.sum(Risk_df.values) + np.sum(Risk_df_dist)) / Risk_df.shape[0] ## (n_RE + dist_bias) / n_contig
                coocur_score_text = coocur_score
            else:
                coocur_score = 1
                coocur_score_text = "No Risk Elements detected in input contigs"
            
            outname_R_df = os.path.join(outpath, "RiskMatrix_{}.csv".format(self.name_tag))
            Risk_df.to_csv(outname_R_df)
            self.rank_fname = outname_R_df
            if coocur_method == "distance":
                outname_R_df_dist = os.path.join(outpath, "RiskMatrix_dist_{}.csv".format(self.name_tag))
                Risk_df_dist.to_csv(outname_R_df_dist)
        
        else: #self.mode == "reads-only"
            coocur_score = 1
            coocur_score_text = "Not Applicable for mode 'reads-only'"
        
        if self.mode in ("default", "reads-only"):
            if weight_dict == None or len(weight_dict) != len(self.dblist):
                weight_dict = {dbname: 1 for dbname in self.dblist}
            
            db_total_weighted_depth_list = []
            for dbname in self.dblist:
                depth_fname = self.depth_fdict[dbname]
                if depth_fname:
                    db_depth_df = pd.read_csv(depth_fname, sep='\t', index_col=0, header=None, names=['Element', 'Depth'])
                    # db_total_weighted_depth = float(db_depth_df.sum().iloc[0]) * weight_dict[dbname] / self.total_reads_num
                    db_basedepth_series = db_depth_df['Depth'] * pd.Series(self.REbases_ddict[dbname]) ## depth * length for each RE
                    db_basedepth_series = db_basedepth_series.dropna()
                    db_total_weighted_depth = float(db_basedepth_series.sum()) * weight_dict[dbname] / self.total_reads_bases
                else:
                    db_total_weighted_depth = 0.0
                db_total_weighted_depth_list.append(db_total_weighted_depth)
            
            risk_module = np.sqrt(np.sum(np.square(db_total_weighted_depth_list)))
            risk_module_text = risk_module
        else: #self.mode == "contigs-only"
            db_total_weighted_depth_list = ['NA' for _ in range(len(self.dblist))]
            risk_module = 1
            risk_module_text = "Not Applicable for mode 'contigs-only'"
        
        risk_index = risk_module * coocur_score
        
        outname_stat = os.path.join(outpath, "RiskStat_{}.tsv".format(self.name_tag))
        ws = open(outname_stat, 'w')
        ws.write("SampleName\tMode\t{}\tRiskModule\tCoocurScore\tRiskIndex\tReadsNum\tBasesNum\tContigsNum\n".format("\t".join(self.dblist)))
        ws.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(self.name_tag, self.mode, "\t".join([str(v) for v in db_total_weighted_depth_list]), 
                                                           risk_module_text, coocur_score_text, risk_index, self.total_reads_num, self.total_reads_bases, self.ncontig))
    
    def ExtractRiskSeqs(self, outpath: str, dbmask_df: pd.DataFrame, min_re_in_contig: int, included_re_in_contig: dict) -> None:
        printTime()
        if self.mode == "reads-only":
            print("ExtractRiskSeqs() is incompatible with --mode 'reads-only'")
        else:
            print("Dumping high risk contigs...")
            record_dict = readFastaFile(self.contigs_fname, to_which='dict')
            outname_fasta = os.path.join(outpath, f"RiskSeqs.{self.name_tag}.fasta")
            Risk_norm_df_raw = pd.read_csv(self.rank_fname, index_col='query_ID')
            
            M8_df_dict = {}
            # for dbname in self.dblist:
            using_dblist = list(included_re_in_contig.values())
            
            Risk_norm_df = Risk_norm_df_raw[using_dblist]
            
            for dbname in using_dblist:
                M8_fname = self.M8_fdict[dbname]
                M8_df = pd.read_csv(M8_fname, sep='\t', index_col='query_ID')
                M8_df_dict[dbname] = M8_df
            
            new_record_dict = {}
            for query_ID in Risk_norm_df.index:
                # seq = record_dict[query_ID]
                risk_norm_row = Risk_norm_df.loc[query_ID]
                if len(risk_norm_row[risk_norm_row > 0]) >= min_re_in_contig: #matched db num >= min_re_in_contig
                    db_info_str_list = []
                    for dbname in using_dblist:
                        M8_df = M8_df_dict[dbname]
                        
                        try:
                            use_rows = M8_df.loc[query_ID]
                        except:
                            pass
                        else:
                            if len(use_rows.shape) > 1:
                                # use_rows = use_rows.iloc[0]
                                for idx in range(use_rows.shape[0]): #check row num
                                    use_rows_single = use_rows.iloc[idx]
                                    target_ID = use_rows_single['target_ID']
                                    # gene_name = use_rows_single['gene_name']
                                    gene_name = dbmask_df.loc[target_ID, 'genename']
                                    start_query = use_rows_single['start_query']
                                    end_query = use_rows_single['end_query']
                                    start_target = use_rows_single['start_target']
                                    end_target = use_rows_single['end_target']
                                    if start_target > end_target:
                                        start_query, end_query = end_query, start_query
                                    db_info_str_list.append("{}##{}##{}##{}".format(target_ID, gene_name, start_query, end_query)) #add target_ID before gene_name
                            else:
                                target_ID = use_rows['target_ID']
                                # gene_name = use_rows['gene_name']
                                gene_name = dbmask_df.loc[target_ID, 'genename']
                                start_query = use_rows['start_query']
                                end_query = use_rows['end_query']
                                start_target = use_rows['start_target']
                                end_target = use_rows['end_target']
                                if start_target > end_target:
                                    start_query, end_query = end_query, start_query
                                db_info_str_list.append("{}##{}##{}##{}".format(target_ID, gene_name, start_query, end_query)) #add target_ID before gene_name
                    new_seqname = "{}| {}".format(query_ID, "; ".join(db_info_str_list))
                    new_record_dict[new_seqname] = record_dict[query_ID]
            writeFastaFromDict(new_record_dict, outname_fasta)
    
    def AddInfoToM8(self, outpath: str, dbmask_df: pd.DataFrame) -> None:
        printTime()
        if self.mode == "reads-only":
            print("AddInfoToM8() is incompatible with --mode 'reads-only'")
        else:
            print("Adding category information to BLAST result...")
            #["blastdbSeqID_original", "blastdbSeqLen", "genename", "genename_alias", "family_bacteria", "category", "mechanism"]
            col_list = ['target_ID_original', 'target_len', 'gene_name', 'gene_name_alias', 'family/bacteria', 'category', 'mechanism']
            for dbname in self.dblist:
                M8_fname = self.M8_fdict[dbname]
                sheet = pd.read_csv(M8_fname, sep='\t')
                outname = os.path.join(outpath, "bp_"+os.path.basename(M8_fname))
                cate_info_df = pd.DataFrame(index=sheet.index, columns=col_list)
                for idx in sheet.index:
                    masked_target_ID = sheet.loc[idx, 'target_ID']
                    target_info_list = dbmask_df.loc[masked_target_ID].to_list()
                    cate_info_df.loc[idx] = target_info_list
                
                newsheet = sheet.join(cate_info_df)
                newsheet.to_csv(outname, index=False, sep='\t')
                self.M8_fdict[dbname] = outname
    
    def CalcAbund(self, outpath: str, dbmask_df: pd.DataFrame, sortby="RPM") -> None:
        printTime()
        if self.mode == "contigs-only":
            print("CalcAbund() is incompatible with --mode 'contigs-only'")
        else:
            print("Calculating RPM/RPKM/BPM abundance...") #abundance of RE (target_ID)
            total_reads_num = self.total_reads_num
            total_bases_num = self.total_reads_bases
            for dbname in self.depth_fdict:
                depth_fname = self.depth_fdict[dbname]
                if depth_fname:
                    if os.path.getsize(depth_fname) > 0:
                        outname = os.path.join(outpath, f"Abund.RE.{self.name_tag}.{dbname}.tsv")
                        outname_gene = os.path.join(outpath, f"Abund.gene.{self.name_tag}.{dbname}.tsv")
                        outname_cate1 = os.path.join(outpath, f"Abund.family.{self.name_tag}.{dbname}.tsv")
                        outname_cate2 = os.path.join(outpath, f"Abund.category.{self.name_tag}.{dbname}.tsv")
                        outname_cate3 = os.path.join(outpath, f"Abund.mechanism.{self.name_tag}.{dbname}.tsv")
                        
                        sheet = pd.read_csv(depth_fname, sep='\t', header=None, index_col=0)
                        sheet.index.name = "Element"
                        sheet.columns = ["depth"]
                        abund_sheet = pd.DataFrame(index=sheet.index)
                        
                        #contig_ID, target_ID, start_pos, end_pos
                        if self.mode == "default":
                            seq_compo_list = [seqname.split("##") for seqname in sheet.index]
                            sheet["hit_length"] = [abs(int(seq_compo[3]) - int(seq_compo[2])) +1 for seq_compo in seq_compo_list]
                            sheet["ref_length"] = [dbmask_df.loc[seq_compo[1], 'blastdbSeqLen'] for seq_compo in seq_compo_list]
                            sheet["gene"] = [dbmask_df.loc[seq_compo[1], 'genename'] for seq_compo in seq_compo_list]
                            sheet["cate1"] = [dbmask_df.loc[seq_compo[1], 'family_bacteria'] for seq_compo in seq_compo_list]
                            sheet["cate2"] = [dbmask_df.loc[seq_compo[1], 'category'] for seq_compo in seq_compo_list]
                            sheet["cate3"] = [dbmask_df.loc[seq_compo[1], 'mechanism'] for seq_compo in seq_compo_list]
                            abund_sheet["RPM"] = sheet["depth"] * 1000000 / total_reads_num
                            abund_sheet["RPKM"] = abund_sheet["RPM"] * 1000 / sheet["ref_length"]
                            abund_sheet["BPM"] = sheet["depth"] * sheet["hit_length"] * 1000000 / total_bases_num
                        elif self.mode == "reads-only":
                            sheet["ref_length"] = [dbmask_df.loc[seqname, 'blastdbSeqLen'] for seqname in sheet.index]
                            sheet["gene"] = [dbmask_df.loc[seqname, 'genename'] for seqname in sheet.index]
                            sheet["cate1"] = [dbmask_df.loc[seqname, 'family_bacteria'] for seqname in sheet.index]
                            sheet["cate2"] = [dbmask_df.loc[seqname, 'category'] for seqname in sheet.index]
                            sheet["cate3"] = [dbmask_df.loc[seqname, 'mechanism'] for seqname in sheet.index]
                            abund_sheet["RPM"] = sheet["depth"] * 1000000 / total_reads_num
                            abund_sheet["RPKM"] = abund_sheet["RPM"] * 1000 / sheet["ref_length"]
                            abund_sheet["BPM"] = abund_sheet["RPM"]
                        
                        abund_sheet_gene = pd.DataFrame(0.0, index=sheet["gene"].unique(), columns=["RPM", "RPKM", "BPM"])
                        abund_sheet_cate1 = pd.DataFrame(0.0, index=sheet["cate1"].unique(), columns=["RPM", "RPKM", "BPM"])
                        abund_sheet_cate2 = pd.DataFrame(0.0, index=sheet["cate2"].unique(), columns=["RPM", "RPKM", "BPM"])
                        abund_sheet_cate3 = pd.DataFrame(0.0, index=sheet["cate3"].unique(), columns=["RPM", "RPKM", "BPM"])
                        abund_sheet_gene.index.name = 'gene_name'
                        abund_sheet_cate1.index.name = 'family/bacteria'
                        abund_sheet_cate2.index.name = 'category'
                        abund_sheet_cate3.index.name = 'mechanism'
                        for idx in sheet.index:
                            gene_name = sheet.loc[idx, "gene"]
                            cate1_name = sheet.loc[idx, "cate1"]
                            cate2_name = sheet.loc[idx, "cate2"]
                            cate3_name = sheet.loc[idx, "cate3"]
                            abund_RE = abund_sheet.loc[idx]
                            abund_sheet_gene.loc[gene_name] += abund_RE
                            abund_sheet_cate1.loc[cate1_name] += abund_RE
                            abund_sheet_cate2.loc[cate2_name] += abund_RE
                            abund_sheet_cate3.loc[cate3_name] += abund_RE
                        
                        if sortby:
                            abund_sheet = abund_sheet.sort_values(by=sortby, ascending=False)
                            abund_sheet_gene = abund_sheet_gene.sort_values(by=sortby, ascending=False)
                            abund_sheet_cate1 = abund_sheet_cate1.sort_values(by=sortby, ascending=False)
                            abund_sheet_cate2 = abund_sheet_cate2.sort_values(by=sortby, ascending=False)
                            abund_sheet_cate3 = abund_sheet_cate3.sort_values(by=sortby, ascending=False)
                            
                        abund_sheet.to_csv(outname, sep='\t')
                        abund_sheet_gene.to_csv(outname_gene, sep='\t')
                        abund_sheet_cate1.to_csv(outname_cate1, sep='\t')
                        abund_sheet_cate2.to_csv(outname_cate2, sep='\t')
                        abund_sheet_cate3.to_csv(outname_cate3, sep='\t')




def checkCallCMD(cmd: str, outname: str, is_cover_old=False, print_skipped=True) -> bool:
    '''If outname not exists, then call cmd
    '''
    if (not os.path.exists(outname)) or is_cover_old:
        subprocess.check_call(cmd, shell=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        return True
    else:
        if print_skipped:
            print("[[Skipped]]")
        return False

def printTime() -> None:
    print("[{}]".format(time.strftime("%Y-%m-%d %H:%M:%S", time.localtime())), end=' ')

def makeDir(dirparh: str, subname: str) -> str:
    make_path = os.path.join(dirparh, subname)
    if not os.path.isdir(make_path):
        os.mkdir(make_path)
    return make_path

def PrepareBlastDB(dbpath: str, dblist: str, is_cover=False) -> None:
    extend_name = "nhr"
    dbtype = "nucl"
    printTime()
    print("Preparing BLAST Database...", end=' ')
    for dbname in dblist:
        dbfile = os.path.join(dbpath, "{}.fasta".format(dbname))
        checkCallCMD("{} -dbtype {} -parse_seqids -in {}".format(MAKEBLASTDB, dbtype, dbfile), "{}.{}".format(dbfile, extend_name), is_cover_old=is_cover, print_skipped=False)
    print("BLAST Database is Ready.")

def PrepareBwaIndex(dbpath: str, dblist: str, is_cover=False) -> None:
    extend_name = "amb"
    printTime()
    print("Preparing BWA Index...", end=' ')
    for dbname in dblist:
        dbfile = os.path.join(dbpath, "{}.fasta".format(dbname))
        checkCallCMD("{} index {}".format(BWA, dbfile), "{}.{}".format(dbfile, extend_name), is_cover_old=is_cover, print_skipped=False)
    print("BWA Index is Ready.")

def readFastaFile(fasta_fname: str, to_which='dict'):
    if to_which == 'dict':
        return {record.description: str(record.seq) for record in SeqIO.parse(fasta_fname, 'fasta')}
    elif to_which == 'list':
        return [record for record in SeqIO.parse(fasta_fname, "fasta")]

def writeFastaFromDict(fasta_dict: dict, outname: str) -> None:
    f2 = open(outname, 'w')
    for item in fasta_dict:
        f2.write(">{}\n".format(item))
        seq = (fasta_dict[item]).upper()
        sep_seqLS = []
        row_seqlen_max = 80
        while len(seq) >= row_seqlen_max:
            sep_seqLS.append(seq[:row_seqlen_max])
            seq = seq[row_seqlen_max:]
        if len(seq) > 0:
            sep_seqLS.append(seq)
        for sep_seq in sep_seqLS:
            f2.write(sep_seq+'\n')
    f2.close()

def renameFastaSeqs(raw_fasta_dict:dict, name_prefix: str) -> dict:
    new_fasta_dict = {}
    i = 0
    for seqname in raw_fasta_dict:
        seq = raw_fasta_dict[seqname]
        i += 1
        new_fasta_dict["{}_{}".format(name_prefix, i)] = seq
    return new_fasta_dict

def checkGZipped(file_path):
    ''' Returns True if file is gzipped and False otherwise.
         The result is inferred from the first two bits in the file read
         from the input path.
         On unix systems this should be: 1f 8b
         Theoretically there could be exceptions to this test but it is
         unlikely and impossible if the input files are otherwise expected
         to be encoded in utf-8.
    '''
    with open(file_path, mode='rb') as fh:
        bit_start = fh.read(2)
    if(bit_start == b'\x1f\x8b'):
        return True
    else:
        return False

# def countFastqReads_Bases(fname: str, is_gzipped=True) -> tuple[int, int]:
def countFastqReads_Bases(fname: str, is_gzipped=True):
    if is_gzipped:
        handle = gzip.open(fname, "rt")
    else:
        handle = open(fname, 'r')
    total_reads_num = 0
    double_seq_len = 0
    for line in handle:
        if line[0] == '@':
            total_reads_num += 1
        if line[0] not in ('@', '+', ' ', '\n'):
            double_seq_len += (len(line)-1)
    total_seq_len = double_seq_len // 2
    return total_reads_num, total_seq_len

def countFastqReads_Bases_pigzAWK(fname: str, is_gzipped=True):
    '''Try using pigz & awk to accelerate gzipped file reading and reads & bases counting'''
    awk_cmd = AWK + r" 'BEGIN {reads=0;bases=0} NR%4==1 && /^@/ {reads++} NR%4==2 {bases+=length} END {print reads,bases}'"
    if is_gzipped:
        cmd = "{} -p {} -dck {} | {}".format(PIGZ, NUM_THREAD, fname, awk_cmd)
    else:
        cmd = "{} {} | {}".format(CAT, fname, awk_cmd)
    
    try:
        proc = subprocess.run(cmd, shell=True, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    except subprocess.CalledProcessError as e:
        print("Parsing (gzipped) reads file: failed to run shell command, trying default functions.")
        total_reads_num, total_seq_len = countFastqReads_Bases(fname, is_gzipped=is_gzipped)
    else:
        output = proc.stdout.strip()
        if not output:
            raise ValueError("Wrong format of fastq file")
        total_reads_num, total_seq_len = map(int, map(float, output.split())) #e.g., '5.43923e+09' must be converted to float first, then to int
    
    if total_reads_num == 0:
        raise ValueError("Num of total reads is 0, please check input reads file.")
    return total_reads_num, total_seq_len

def countFastaBases(fasta_fname: str) -> dict:
    fasta_dict = readFastaFile(fasta_fname, to_which='dict')
    seq_len_dict = {}
    for seqname in fasta_dict:
        seq_len_dict[seqname] = len(fasta_dict[seqname])
    return seq_len_dict


if __name__ == "__main__":
    params = _getRankerArgs()
    
    t1 = time.time()
    ## Initialization
    if params.nanopore and params.pacbio:
        print("Conflict parameters '--nanopore' and '--pacbio'")
        exit(1)
    elif params.nanopore:
        Reads_Type = "nanopore"
    elif params.pacbio:
        Reads_Type = "pacbio"
    else:
        Reads_Type = "illumina"
    
    is_Cover_Old_File = True if params.force else False
    is_Rename_Contig = False if params.no_rename_contigs else True
    
    Out_Path = params.output
    Contigs_Fname = params.contigs
    Reads_Fname1 = params.reads1
    Reads_Fname2 = params.reads2
    if not Reads_Fname2:
        Reads_Fname2 = ''
    
    Mode = params.mode
    if Mode == "default":
        if not Contigs_Fname:
            print("Required parameter '-c' / '--contigs'")
            exit(1)
        elif not Reads_Fname1:
            print("Required parameter '-r' / '--reads1'")
            exit(1)
    elif Mode == "reads-only":
        if Contigs_Fname:
            print("Ignoring input contigs: {}".format(Contigs_Fname))
        elif not Reads_Fname1:
            print("Required parameter '-r' / '--reads1'")
            exit(1)
    elif Mode == "contigs-only":
        if not Contigs_Fname:
            print("Required parameter '-c' / '--contigs'")
            exit(1)
        elif Reads_Fname1:
            print("Ignoring input reads: {} {}".format(Reads_Fname1, Reads_Fname2))
    else:
        print("Please select a '--mode' in 'reads-only', 'contigs-only' or 'default'")
        exit(1)
    
    Coocur_Method = params.coocur_method
    if Coocur_Method not in ('distance', 'count'):
        print("Please select a '--coocur_method' in 'distance' or 'count'")
        exit(1)
    Coocur_Dist_W = params.coocur_dist_w
    Coocur_Dist_B = params.coocur_dist_b
    
    Seq_MinLen = params.minlen
    NUM_THREAD = params.threads
    BLAST_EVALUE = params.blast_evalue
    PERC_IDENTITY = 100*params.blast_identity
    CDHIT_IDENTITY = params.cdhit_identity
    Filter_Criteria = "identity>={} & cover_len>={}".format(100*params.blast_identity, params.blast_cover_len) #for BLAST M8 result
    Colinear_Min_NonCross_Len = params.blast_cover_len #for BLAST M8 result
    
    Program_Dir_Path = os.path.dirname(os.path.abspath(__file__))
    Db_Path = os.path.join(Program_Dir_Path, "ranker_db")
    if params.database:
        Db_Path = params.database
    Db_Path_fasta = os.path.join(Db_Path, "db_fasta")
    Db_List = ["CARD", "MGE", "VFDB"]
    Weight_List = params.weight
    # Weight_List_Str = params.weight
    # Weight_List = [int(Weight_Str) for Weight_Str in Weight_List_Str.split(',')]
    if len(Weight_List) != 3:
        print("Failed to set database weight.")
        exit(1)
    
    Weight_Dict = {Db_List[i]: Weight_List[i] for i in range(len(Db_List))}
    
    Seqname_Lendict_Fname = os.path.join(Db_Path, "ranker_blastdb_metadata.tsv")
    
    PreIncluded_RE_Dict = {"ARG": "CARD", "MGE": "MGE", "VF": "VFDB"}
    Included_RE_List = [Included_RE.strip() for Included_RE in params.included_re_in_contig.split(',')]
    try:
        Included_RE_Dict = {Included_RE: PreIncluded_RE_Dict[Included_RE] for Included_RE in Included_RE_List}
    except KeyError:
        print(f"Invalid included RE name '--include_re_in_contig {params.included_re_in_contig}', please specify included REs in 'ARG,MGE,VF'.")
        exit(1)
    Min_RE_in_Contig = params.min_re_in_contig
    if Min_RE_in_Contig < 1:
        print(f"Invalid minimal number of RE category in contig: {params.min_re_in_contig}, --min_re_in_contig is set to 1.")
        Min_RE_in_Contig = 1
    if Min_RE_in_Contig > 3:
        print(f"Invalid minimal number of RE category in contig: {params.min_re_in_contig}, --min_re_in_contig is set to 3.")
        Min_RE_in_Contig = 3
    
    ## Start Run
    if Mode == "default":
        Tmp_Path = makeDir(Out_Path, "temp")
        M8_Path = makeDir(Out_Path, "output_M8")
        M8pp_Path = makeDir(Out_Path, "preprocessed_M8")
        Risk_Elements_Path = makeDir(Out_Path, "risk_elements")
        Risk_Result_Path = makeDir(Out_Path, "risk_result")
        Extract_Fasta_Path = makeDir(Out_Path, "coocur_structures")
        M8cate_Path = makeDir(M8pp_Path, "annotated_M8")
        Abund_Path = makeDir(Out_Path, "abundance")

        DbMask_Df = pd.read_csv(Seqname_Lendict_Fname, sep='\t', index_col=0)

        Sample_Obj = Sample(Contigs_Fname, Db_Path_fasta, Db_List, Reads_Fname1, Reads_Fname2, reads_type=Reads_Type, mode=Mode)
        Sample_Obj.SeqPreprocess(Tmp_Path, minlen=Seq_MinLen, is_rename_contigs=is_Rename_Contig)

        if Sample_Obj.ncontig < params.minnum:
            print("No enough contigs!")
        else:
            Sample_Obj.Blast(M8_Path, is_cover_old=is_Cover_Old_File)
            Sample_Obj.M8Preprocess(M8pp_Path, is_pos_max=True, criteria=Filter_Criteria, noncross_len=Colinear_Min_NonCross_Len)
            Sample_Obj.PickRESeqs(Risk_Elements_Path)
            Sample_Obj.Cdhit(Risk_Elements_Path, is_cover_old=is_Cover_Old_File)
            Sample_Obj.GetDepth(Risk_Elements_Path, is_cover_old=is_Cover_Old_File)
            Sample_Obj.RankRisk(Risk_Result_Path, weight_dict=Weight_Dict, coocur_method=Coocur_Method, coocur_dist_w=Coocur_Dist_W, coocur_dist_b=Coocur_Dist_B)
            Sample_Obj.ExtractRiskSeqs(Extract_Fasta_Path, DbMask_Df, Min_RE_in_Contig, Included_RE_Dict)
            Sample_Obj.AddInfoToM8(M8cate_Path, DbMask_Df)
            Sample_Obj.CalcAbund(Abund_Path, DbMask_Df)
    
    elif Mode == "contigs-only":
        Tmp_Path = makeDir(Out_Path, "temp")
        M8_Path = makeDir(Out_Path, "output_M8")
        M8pp_Path = makeDir(Out_Path, "preprocessed_M8")
        Risk_Elements_Path = makeDir(Out_Path, "risk_elements")
        Risk_Result_Path = makeDir(Out_Path, "risk_result")
        Extract_Fasta_Path = makeDir(Out_Path, "coocur_structures")
        M8cate_Path = makeDir(M8pp_Path, "annotated_M8")
        
        DbMask_Df = pd.read_csv(Seqname_Lendict_Fname, sep='\t', index_col=0)
        
        Sample_Obj = Sample(Contigs_Fname, Db_Path_fasta, Db_List, Reads_Fname1, Reads_Fname2, reads_type=Reads_Type, mode=Mode)
        Sample_Obj.SeqPreprocess(Tmp_Path, minlen=Seq_MinLen, is_rename_contigs=is_Rename_Contig)
        
        if Sample_Obj.ncontig < params.minnum:
            print("No enough contigs!")
        else:
            Sample_Obj.Blast(M8_Path, is_cover_old=is_Cover_Old_File)
            Sample_Obj.M8Preprocess(M8pp_Path, is_pos_max=True, criteria=Filter_Criteria, noncross_len=Colinear_Min_NonCross_Len)
            Sample_Obj.PickRESeqs(Risk_Elements_Path)
            Sample_Obj.RankRisk(Risk_Result_Path, coocur_method=Coocur_Method, coocur_dist_w=Coocur_Dist_W, coocur_dist_b=Coocur_Dist_B)#, weight_dict=None
            Sample_Obj.ExtractRiskSeqs(Extract_Fasta_Path, DbMask_Df, Min_RE_in_Contig, Included_RE_Dict)
            Sample_Obj.AddInfoToM8(M8cate_Path, DbMask_Df)
    
    elif Mode == "reads-only":
        Tmp_Path = makeDir(Out_Path, "temp")
        Risk_Elements_Path = makeDir(Out_Path, "risk_elements")
        Risk_Result_Path = makeDir(Out_Path, "risk_result")
        Abund_Path = makeDir(Out_Path, "abundance")
        
        DbMask_Df = pd.read_csv(Seqname_Lendict_Fname, sep='\t', index_col=0)
        
        Sample_Obj = Sample(Contigs_Fname, Db_Path_fasta, Db_List, Reads_Fname1, Reads_Fname2, reads_type=Reads_Type, mode=Mode)
        Sample_Obj.SeqPreprocess(Tmp_Path)
        Sample_Obj.GetDepth(Risk_Elements_Path, is_cover_old=is_Cover_Old_File)
        Sample_Obj.RankRisk(Risk_Result_Path, weight_dict=Weight_Dict)#, coocur_method=None, coocur_dist_w=, coocur_dist_b=
        Sample_Obj.CalcAbund(Abund_Path, DbMask_Df)
    
    t2 = time.time()
    printTime()
    print("All done. Time elapsed: {:.2f}s.".format(t2-t1))
    
