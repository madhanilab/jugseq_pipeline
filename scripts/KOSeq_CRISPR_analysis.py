#notes 3/1/2022
#bowtie2 requires exporting genome directory as environmental variable
#bowtie2 -x CNA3 -U test_prebowtie_R2.fastq -S trim2_D.sam --local -N 1
#cutadapt -a GCGGATAACAATTTCACACAGG -Q 25 -m 20 -o test_trim_R2.fastq -p test_trim_R1.fastq test_R2.fastq test_R1.fastq > cutadapt_report.txt
#only care about R2 adapter
#only care about R1 quality score (R2 is being aligned, R1 (sgrna) is being filtered)
    #fna = pyfaidx.Fasta(settings.bowtiepath + 'GCF_000149245.1_CNA3_genomic.fna')
    #don't forget, pyfaidx is 0 based, start inclusive, end exclusive, 
    #for - strand, cut site is position + 6 - 1
    #for + strand, cut site is position + 17 - 1
    #for - strand, guide is position -1 : pos + 23 - 1, RC 
    #e.g. 1717 = [1716:1739] (includes NGG)

#pseudocode
#trim excess information from names of reads (2:N:0:1)
#pipe raw .fastq through cutadapt, trim M13/R primer and anything behind it
#write trimmed .fastq files

#initial cutadapt pass will call:
#arg = ["cutadapt", "-a", "GCGGATAACAATTTCACACAGG", "-Q", "25", "-m", "20"]
#-a will remove M13 adapter from 3' end of R2
#-Q will trim R1 for any reads below quality score 25
#-m will discard the pair of reads if either len(r1 or r2) < 20
#this is due to the default value --pair-filter=any for cutadapt (see cutadapt documentation)

import os, csv
import subprocess
import tqdm
import pysam
from multiprocessing.dummy import Pool as ThreadPool
from os import walk

#repo root, one level up from scripts/
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

#general settings for this module. Rearrange to fit your file/folder structure
class set:
    def __init__(self):
        self.basepath = REPO + '/run/output/'
        self.path = REPO + '/run/reads/' #path to reads
        #path to folder with .bt2 files for genome you intend to align against
        self.bowtiepath = REPO + '/run/cna3/'
        self.datapath = REPO + '/data/'
        self.sglibrary = 'Cneo_sglibrary.csv' #'Cneo_sglibrary_v2.csv' for version2
        self.sampath = self.basepath + '/sam_files/'
        self.logpath = self.basepath + '/logs/'
        #point the below to where umi_handle.awk lives
        self.umihandlepath = REPO + '/scripts/umi_handle.awk'
        self.tqdm = None #leave this alone its for progress bars
        self.i5_is_r2 = True #set to True if your basecalling format returns I5 as R2
        for path in [self.basepath, self.bowtiepath, self.sampath, self.logpath]:
            if not os.path.exists(path):
                os.makedirs(path)

class guide_class:
    def __init__(self):
        self.total_count = 0
        self.read_dists = []
        self.sgRNA_count = 0
        self.tandem_count = 0
        self.wrong_count = 0
        self.target_name = 'blank'
    #var refname assigned dynamically
    #var breakpoint assigned dynamically

#primary execution block
def execute():
    #values correspond to prefixes of fastq files, e.g. "cn-mut-library-1-2_S1_L001"
    name_root_list = get_fastq_and_sanitize(settings.path)
    print('processing # files:', len(name_root_list))
    cutadapt_and_bowtie(name_root_list)
    umi_tools(name_root_list)
    count_hits(name_root_list)

def umi_tools(name_root_list):
    for name_root in name_root_list:
        pysam.sort("-o", settings.sampath+name_root+'_clean.sam', settings.sampath+name_root+'.sam')
        arg = ["umi_tools", "dedup", "--umi-separator=~",
                "--stdin="+settings.sampath+name_root+'_clean.sam', 
                "--stdout="+settings.sampath+name_root+'_dedup.sam',
                "--in-sam", "--out-sam", name_root]
        call_arg(arg)

#change directories before calling arg
def call_bowtie(bowtie_arg):
    os.chdir(settings.bowtiepath)
    call_arg(bowtie_arg)

def call_arg(arg_ : list):
    #arg = arg_[:-1] #at what point did this make sense?
    p = subprocess.Popen(arg_, stdout = subprocess.PIPE, stderr = subprocess.PIPE)
    p.wait()
    name_root = arg_[-1].split('/')[-1]
    with open(settings.logpath + name_root + '.log', 'w') as log:
        for line in p.stdout:
            log.write(line.decode())
        for line in p.stderr:
            log.write(line.decode())
    settings.pbar.update(1)

def count_hits(name_root_list):    
    settings.pbar = tqdm.tqdm(total = len(name_root_list))
    for name_root in name_root_list:
        gdict = parse_sgRNA_library() #guide dictionary
        gdict['unmapped'] = guide_class()

        sampath_ = settings.sampath + name_root + '_dedup.sam'
        sam_file = pysam.AlignmentFile(sampath_)

        for read in sam_file:
            sg = read.query_name.split('$!')[1][0:20]
            if sg in gdict.keys():
                gdict[sg].total_count += 1
                if read.reference_name == gdict[sg].refname:
                    #suitable to directly compare ref_start/end - 0indexed_cutsite
                    dist_start = int(read.reference_start) - gdict[sg].breakpoint
                    dist_end = int(read.reference_end) - gdict[sg].breakpoint
                    dist = min(abs(dist_start), abs(dist_end))
                    if dist < 2000:
                        gdict[sg].read_dists.append(dist)
                    else:
                        gdict[sg].wrong_count += 1
                elif read.reference_name == 'sgRNA_cassette' and read.is_reverse: #short fragment case
                    gdict[sg].sgRNA_count += 1
                #tandem insertion case, falls through from previous condition
                elif (read.reference_name == 'sgRNA_cassette' and not read.is_reverse) or \
                        read.reference_name == 'NAT_cassette': 
                    gdict[sg].tandem_count += 1
                elif read.reference_name != 'sgRNA_cassette' and read.reference_name != 'NAT_cassette': #increment for somewhere else in genome
                    gdict[sg].wrong_count += 1
                else: #nothing should show up here, check the logs
                    with open(settings.basepath + '/weird.log', 'a') as outfile:
                        outfile.write(read.reference_name, read.query_name)

            else: #if sgRNA has a sequencing error, cloning error, or other error
                if sg == 'CTAGATGCGAGATATCCTCA':
                    continue
                elif read.reference_name == 'sgRNA_cassette' and read.is_reverse: #short fragment case
                    gdict['unmapped'].sgRNA_count += 1
                elif (read.reference_name == 'sgRNA_cassette' and not read.is_reverse) or \
                        read.reference_name == 'NAT_cassette': 
                    gdict['unmapped'].tandem_count += 1
                else: #increment
                    gdict['unmapped'].wrong_count += 1
                gdict['unmapped'].total_count += 1
        settings.pbar.update(1)

        with open(settings.basepath+'/'+name_root+'.csv', 'w') as csvfile:
            writer = csv.writer(csvfile, delimiter=',')        
            for sg in gdict.keys():
                writer.writerow([gdict[sg].target_name, sg, gdict[sg].total_count, len(gdict[sg].read_dists), 
                                gdict[sg].sgRNA_count, gdict[sg].tandem_count, gdict[sg].wrong_count])


def parse_sgRNA_library():
    #constant translation table for chromosome names
    chr_dict = {
        'CP003820.1' : 'NC_026745.1',
        'CP003821.1' : 'NC_026746.1',
        'CP003822.1' : 'NC_026747.1',
        'CP003823.1' : 'NC_026748.1',
        'CP003824.1' : 'NC_026749.1',
        'CP003825.1' : 'NC_026750.1',
        'CP003826.1' : 'NC_026751.1',
        'CP003827.1' : 'NC_026752.1',
        'CP003828.1' : 'NC_026753.1',
        'CP003829.1' : 'NC_026754.1',
        'CP003830.1' : 'NC_026755.1',
        'CP003831.1' : 'NC_026756.1',
        'CP003832.1' : 'NC_026757.1',
        'CP003833.2' : 'NC_026758.1',
        'nowhere' : 'nowhere'
    }
    sg_dict = {}
    with open(settings.datapath + settings.sglibrary) as sg:
        for line_ in sg:
            guide = guide_class()
            line = line_.rstrip().split(',')

            #splitting up elements of Cneo_sglibrary.csv            
            key = str(line[0])
            refname, coord = line[1].split(':')
            try:
                guide.refname = chr_dict[refname]
            except:
                raise Exception('issue with sgRNAlibrary')
            strand = line[2]

            #find breakpoint depending on strand and adjust index to 0-index
            if strand == '+':
                guide.breakpoint = int(coord) + 16
            elif strand == '-':
                guide.breakpoint = int(coord) + 5
            sg_dict[key] = guide
            guide.target_name = line[3]
    return sg_dict

def cutadapt_and_bowtie(name_root_list : list):
    #### indicates for multiprocessing use
    args = []
    bowtie_args = []
    #write cmdline args to be called later
    for name_root in name_root_list:
        pnameroot = settings.path + name_root
        #for cutadapt logic settings, see header of program
        arg = ["cutadapt", "-a", "GCGGATAACAATTTCACACAGG", "-Q", "25", 
                "-m", "20", "--max-n", "0",
                "-o", str(pnameroot + '_trim_umi_R2.fastq'),
                "-p", str(pnameroot + '_trim_umi_R1.fastq'),
                str(pnameroot + '_umi_R2.fastq'),
                str(pnameroot + '_umi_R1.fastq')]
        args.append(arg)
        bowtie_arg = ["bowtie2", "-x", "CNA3", "-U", 
                    pnameroot + '_prebowtie_R2.fastq', "-S", 
                    settings.sampath + name_root + '.sam', "--local", "-N", "1"]
        bowtie_args.append(bowtie_arg)

    #multiprocessing block
    #sif can't handle more than 1 thread :C
    pool = ThreadPool(8)     #can designate # of threads here if desired, defaults to #cores otherwise
    settings.pbar = tqdm.tqdm(total = 4 * len(args)) #timing and progress bar
    pool.map(add_umi, name_root_list)
    pool.map(call_arg, args) #call cutadapt to trim reads with poor quality
    pool.map(add_read2, name_root_list)
    pool.map(call_bowtie, bowtie_args) #call_bowtie adds wrapper for os.changedir to call_arg
    pool.close()
    pool.join()
    settings.pbar.close()

#put UMI from I1 read in namespace of both R1 and R2 reads
def add_umi(name_root):
    if settings.i5_is_r2:
        destin_1 = settings.path + name_root + '_R3_001.fastq'
        destin_2 = settings.path + name_root + '_R1_001.fastq'
        source = settings.path + name_root + '_R2_001.fastq'
    else:
        destin_1 = settings.path + name_root + '_R2_001.fastq'
        destin_2 = settings.path + name_root + '_R1_001.fastq'
        source = settings.path + name_root + '_I1_001.fastq'
    outfile_name = settings.path + name_root + '_umi_R2.fastq'
    add_data_to_namespace(destin_1, source, outfile_name, "$!")
    outfile_name = settings.path + name_root + '_umi_R1.fastq'
    add_data_to_namespace(destin_2, source, outfile_name, "$!")
    settings.pbar.update(1)
    
def add_read2(name_root):
    pnameroot = settings.path + name_root
    outfile_name = pnameroot + '_prebowtie_R2.fastq'
    add_data_to_namespace(
        pnameroot + '_trim_umi_R2.fastq', 
        pnameroot + '_trim_umi_R1.fastq',
        outfile_name, "~")
    settings.pbar.update(1)

#reads directory and strips I1/I2/R1/R2, returning list of filename roots
def get_fastq_and_sanitize(path):
    filenames = next(walk(path), (None, None, []))[2]  # [] if no files
    file_dict = {}
    for file in [f.split('_') for f in filenames]:
        try:
            temp_name = ''.join(file[1:(len(file)-2)])
            if str(file[1]) != 'S0' and temp_name not in file_dict.keys():
                #file naming structure can throw off this code chunk
                #if lanesplitting was turned off, L001 may be absent from name
                file_dict[temp_name] = '_'.join(file[i] for i in range(len(file) - 2))
        except:
            raise Exception('issue with fastq filenames. Did you rename your fastq to custom names? Ensure they have near-default formatting')
    return list(file_dict.values())

def add_data_to_namespace(destin_fq, source_fq, outfile_name, sep):
    #general form of awk command is as follows:
    #awk -v SEP='$!' -f ./umi_handle.awk <(paste CNML9_S3_R2_001.fastq CNML9_S3_I1_001.fastq) > headers.txt
    pastearg = ["paste", destin_fq, source_fq]
    arg = ["awk", "-v", str("SEP=" + sep), "-f",
        str(settings.umihandlepath)]
    p = subprocess.Popen(pastearg, stdout = subprocess.PIPE)
    with open(outfile_name, 'w') as outfile:
        p2 = subprocess.Popen(arg, stdin=p.stdout, stdout = outfile)
        p2.communicate()
    p.wait()

if __name__ == '__main__':
    settings = set()
    execute()