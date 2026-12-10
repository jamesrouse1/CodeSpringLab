import config_store
from example_data import example_directory
import importlib
import types
import pandas as pd
import os
import time
import re
from IPython.display import IFrame,clear_output,HTML,Image
import shutil
import seaborn as sns
import matplotlib.pyplot as plt
from pandas import DataFrame
import imgkit

def _load_config_module():
    try:
        cfg = importlib.import_module("config")
        return importlib.reload(cfg)
    except ImportError:
        return types.SimpleNamespace(
            project_name="example_dataset",
            parameters_exist="n",
            results_directory="../../csl_results/"
        )

config = _load_config_module()

ANALYSIS_TYPE='chip'
project_name=getattr(config, 'project_name', 'example_dataset')
param=getattr(config, 'parameters_exist', 'n')
res_dir=getattr(config, 'results_directory', '../../csl_results/')

CHIP_GENOME_RESOURCES = {
    "mouse": {
        "genome_version": "mouse_gencodeM39",
        "label": "Mouse GRCm39 / GENCODE M39",
        "effective_genome_size": "2654621783",
        "macs2_genome_size": "1.87e+9",
        "bowtie2_index": "/grid/bsr/data/data/utama/genome/mouse_gencodeM39/bowtie2_index/GRCm39_gencodeM39",
        "chrom_sizes": "/grid/bsr/data/data/utama/genome/mouse_gencodeM39/GRCm39.chrom.sizes",
        "tss_bed": "/grid/bsr/data/data/utama/genome/mouse_gencodeM39/gencode.vM39.annotation_onlyChrNoMito.bed",
        "gtf": "/grid/bsr/data/data/utama/genome/mouse_gencodeM39/gencode.vM39.primary_assembly.annotation.gtf",
        "homer_genome": "mm39",
    },
    "human": {
        "genome_version": "human_gencode50",
        "label": "Human GRCh38 / GENCODE v50",
        "effective_genome_size": "2913022398",
        "macs2_genome_size": "2.7e+9",
        "bowtie2_index": "/grid/bsr/data/data/utama/genome/human_gencode50/bowtie2_index/GRCh38_gencode50",
        "chrom_sizes": "/grid/bsr/data/data/utama/genome/human_gencode50/GRCh38.chrom.sizes",
        "tss_bed": "/grid/bsr/data/data/utama/genome/human_gencode50/gencode.v50.annotation_onlyChrNoMito.bed",
        "gtf": "/grid/bsr/data/data/utama/genome/human_gencode50/gencode.v50.primary_assembly.annotation.gtf",
        "homer_genome": "hg38",
    },
}

def chip_genome_resources(genome):
    key = str(genome).strip().lower()
    if key not in CHIP_GENOME_RESOURCES:
        raise ValueError("ChIP-seq genome must be 'mouse' or 'human', not: "+str(genome))
    return CHIP_GENOME_RESOURCES[key].copy()


CONFIG_KEYS = config_store.CONFIG_KEYS

def _analysis_type():
    return config_store.infer_analysis_type(ANALYSIS_TYPE)

def _config_value(key, default=""):
    value = getattr(config, key, default)
    if default != "" and len(str(value).strip()) == 0:
        return default
    return value

def _as_config_dir(path):
    if path is None:
        return ""
    path = os.path.expanduser(str(path).strip())
    if len(path) == 0:
        return ""
    return path.rstrip("/")

def _with_slash(path):
    path = _as_config_dir(path)
    if len(path) == 0:
        return path
    return path+"/"

def _config_snapshot():
    values = {}
    for key in CONFIG_KEYS:
        if hasattr(config, key):
            values[key] = getattr(config, key)
    values.setdefault("analysis_type", _analysis_type())
    values.setdefault("project_name", project_name)
    values.setdefault("parameters_exist", param)
    values.setdefault("results_directory", res_dir)
    return values

def _save_config_updates(**updates):
    global project_name
    global param
    global res_dir

    values = _config_snapshot()
    for key, value in updates.items():
        if value is None:
            continue
        if isinstance(value, str):
            value = os.path.expanduser(value.strip())
        values[key] = value
    config_store.save_config_values(values, analysis_type=_analysis_type())
    importlib.invalidate_caches()
    cfg = _load_config_module()
    project_name = getattr(cfg, "project_name", project_name)
    param = getattr(cfg, "parameters_exist", param)
    res_dir = getattr(cfg, "results_directory", res_dir)
    return cfg

def _saved_or_prompt(key, prompt, default="", example=None):
    value = _config_value(key, default)
    if value is not None and len(str(value).strip()) > 0:
        value = str(value).strip()
        print("Using saved "+key+": "+value)
        return value
    print("========================================")
    print(prompt)
    if example is not None:
        print("\033[91m"+"If you want to use our example dataset, use:"+"\x1b[0m")
        print("\033[94m"+example+"\x1b[0m")
    value = os.path.expanduser(input().strip())
    _save_config_updates(**{key: value})
    return value

def _comparison_from_config(ref_example, comp_example):
    refcond = _config_value("refcond", "")
    compared = _config_value("compared", "")
    if len(str(refcond).strip()) == 0:
        print("========================================")
        print("Which phenotype/condition/replicate/batch should be the reference/baseline?(e.g "+ref_example+")")
        refcond = input().strip()
    else:
        print("Using saved reference/baseline: "+str(refcond))
    if len(str(compared).strip()) == 0:
        print("========================================")
        print("Which phenotype/condition/replicate/batch to compare?(e.g "+comp_example+")")
        compared = input().strip()
    else:
        print("Using saved comparison: "+str(compared))
    _save_config_updates(refcond=refcond, compared=compared)
    return str(refcond), str(compared)


def Tree():
    
    global res_dir
    
    cmd = "tree "+res_dir
    print(os.popen(cmd).read())

def DeleteJobs(jobid):
    
    for i in range(len(jobid)):
        command = "scancel "+jobid[i]
        #command = "qdel "+jobid[i]
        jobdel = os.popen(command).read().splitlines()
        print('Deleting job ID: '+jobid[i])
        while True:
            command = "squeue -u $USER"
            #command = "qstat"
            del_status = os.popen(command).read().splitlines()
            if len(del_status) == 1:
            #if del_status == []:
                break
            else:
                del_stat = pd.DataFrame(del_status)[0][1:].str.split(expand=True)[0].str.contains(jobid[i]).any()
                if del_stat == False:
                    break
            time.sleep(5)
            
def DeleteOneJob(jobid):

    command = "scancel "+jobid[0]
    #command = "qdel "+jobid[0]
    jobdel=os.popen(command).read().splitlines()
    print('Deleting job ID: '+jobid[0])
    while True:
        command = "squeue -u $USER"
        #command = "qstat"
        del_status=os.popen(command).read().splitlines()
        if len(del_status) == 1:
        #if del_status == []:
            break
        else:
            del_stat = pd.DataFrame(del_status)[0][1:].str.split(expand=True)[0].str.contains(jobid[0]).any()
            if del_stat == False:
                break
        time.sleep(5)
            
def Qstat(jobid):
        
    print("==================================")
    starttime = time.time()
    while True:
        command = "squeue -u $USER"
        #command = "qstat"
        running_status = os.popen(command).read().splitlines()
    
        clear_output(wait=True)

        if len(running_status) == 1:
        #if running_status == []:
            print("All jobs done !" )
            print(".........................")
            print("Running time: "+str( round( ((time.time() - starttime) / 60) , 2 ) )+" minutes")
            runstat = "done"
        elif pd.DataFrame(running_status)[0][1:].str.split(expand=True)[0].str.contains('|'.join(jobid)).any():
        #elif pd.DataFrame(running_status)[0][2:].str.split(expand=True)[0].str.contains('|'.join(jobid)).any():

            all_stat = pd.DataFrame(running_status)[0][1:].str.split(expand=True)[4]            
            #all_stat = pd.DataFrame(running_status)[0][2:].str.split(expand=True)[4]
            id_sub = pd.DataFrame(running_status)[0][1:].str.split(expand=True)[0].str.contains('|'.join(jobid))
            #id_sub = pd.DataFrame(running_status)[0][2:].str.split(expand=True)[0].str.contains('|'.join(jobid))
            id_stat = all_stat[id_sub]
            status_stat = id_stat.value_counts().rename(index={'R':'Number of jobs still running = ',
                                                'PD':'Number of jobs waiting in line = ',
                                                'CG' : 'Number of jobs still finishing = ',
                                                'CD' : 'Number of jobs completed = ',
                                                'F' : 'Number of jobs failed = ',
                                                'CA' : 'Number of jobs cancelled = ',
                                                'TO' : 'Number of jobs timeout = ',
                                                'CF' : 'Number of jobs configuring = '
                                                })
            #status_stat = id_stat.value_counts().rename(index={'r':'Number of jobs still running = ',
            #                                        'qw':'Number of jobs waiting in line = ',
            #                                        't':'Number of jobs about to run = ',
            #                                        'Rt':'Number of jobs about to run = ',
            #                                        'Rr':'Number of jobs about to run = ',
            #                                        'Eqw':'Number of jobs cannot run (server error) = '
            #                                       })
            print(status_stat)
            print(".........................")
            print("Running time: "+str( round( ((time.time() - starttime) / 60) , 2 ) )+" minutes")
            runstat = "undone"
        else:
            print("All jobs done !" )
            print(".........................")
            print("Running time: "+str( round( ((time.time() - starttime) / 60) , 2 ) )+" minutes")
            runstat = "done"
    
        if runstat=="done":
            break
        time.sleep(10)

def ListDir(directory):
        
    print("Here's the list of contents:")
    print("Index")
    dirlist = pd.Series(os.listdir(directory))
    print(dirlist)
    
    return dirlist

def filetransfer_Prep():
        
    global project_name
    global param
    global res_dir
    
    os.makedirs(res_dir+project_name+"/data/",exist_ok=True)
    #os.makedirs(res_dir+project_name+"/data/manifest/",exist_ok=True)
    os.makedirs(res_dir+project_name+"/log/",exist_ok=True)
    
    if os.path.exists(res_dir+project_name+"/log/output_listFastq.txt") & os.path.exists(res_dir+project_name+"/log/error_listFastq.txt"):
        os.remove(res_dir+project_name+"/log/output_listFastq.txt")
        os.remove(res_dir+project_name+"/log/error_listFastq.txt")
    if param == "n":
        read_path_destination = res_dir+project_name+"/data/fastq/"
        #print("Read files will be copied to "+res_dir+project_name+"/data/fastq/")
        print("==================================")
        print("Here's the list of available genomes:")
        genome_list = pd.Series(['human','mouse'])
        print("Index")
        print(genome_list)
        print("==================================")
        print("Specify the index to the genome:(e.g 0)")
        print("\033[91m"+"If you want to use our example dataset, type the number"+"\033[94m"+" 1"+"\x1b[0m")
        genome_index = int(input())
        genome = genome_list[genome_index]
        print("==================================")
        print("Copy the path to your original read files folder:")
        print("\033[91m"+"If you want to use our example dataset, copy and paste this path below,"+"\x1b[0m")
        print(example_directory("chip", "fastq"))
        read_path_original = input()
        read_path_original = os.path.expanduser(read_path_original)
        print("==================================")
        print("Do you want to copy your fastq files to your home folder? Only recommended if the files are not in your lab/home folder yet or they will be removed in the near future:(y/n)")
        copyfastq = input()
        if copyfastq == 'n':
            read_path_destination = read_path_original
            os.makedirs(res_dir+project_name+"/data/fastq/",exist_ok=True)
        else:
            print("Read files will be copied to "+res_dir+project_name+"/data/fastq/")
        print("==================================")
        print("Copy the path to design matrix folder (If it's in your home folder, type tilde sign ~):")
        print("\033[91m"+"If you want to use our example dataset, copy and paste this path below,"+"\x1b[0m")
        print(example_directory("chip", "manifest"))
        inpath_design = input()
        inpath_design = os.path.expanduser(inpath_design)
        print("==================================")
        print("You'll be working with "+"\033[91m"+project_name+"\x1b[0m"+" folder")
        print("Re-running any cell will overwrite exisiting outputs in folder "+"\033[91m"+project_name+"\x1b[0m")
        print("If you don't want to overwrite, please re-run this cell and specify different unique"+"\033[91m project_name")
    
        scriptpath_listdir = "../scripts_DoNotTouch/fastq/qsub_listdir.sh"
        scriptpath_copy = "../scripts_DoNotTouch/fastq/qsub_copy.sh"
    
        des=pd.read_table(inpath_design+"/design_matrix.txt")
        filename=des.iloc[:,len(des.columns)-1]
        if filename.str.contains('_R2_').any() ==True:
            pairing = 'y'
        else:
            pairing = 'n'

        _save_config_updates(project_name=project_name,
                             parameters_exist=param,
                             results_directory=res_dir,
                             read_path_original=read_path_original,
                             read_path_destination=read_path_destination,
                             genome=genome,
                             pairing=pairing,
                             inpath_design=inpath_design,
                             scriptpath_listdir=scriptpath_listdir,
                             scriptpath_copy=scriptpath_copy)

    else:
    
        required = ["read_path_original", "read_path_destination", "genome", "pairing", "inpath_design", "scriptpath_listdir", "scriptpath_copy"]
        missing = [key for key in required if len(str(_config_value(key, "")).strip()) == 0]
        if missing:
            print("Saved project setup is missing: "+", ".join(missing))
            print("Please answer the setup prompts once; the values will be saved for the next tools.")
            param = "n"
            return filetransfer_Prep()

        read_path_original=_config_value("read_path_original")
        read_path_destination=_config_value("read_path_destination")
        genome=_config_value("genome")
        pairing=_config_value("pairing")
        inpath_design=_config_value("inpath_design")
        scriptpath_listdir=_config_value("scriptpath_listdir")
        scriptpath_copy=_config_value("scriptpath_copy")
        print("Using saved project setup from the project config.")

    #command = "sbatch "+scriptpath_listdir+" "+read_path_original+" "+project_name
    ##command = "source "+scriptpath_listdir+" "+read_path_original+" "+project_name
    ##joblist=os.popen(command).read().splitlines()
    ##print(joblist)
    
    #return read_path_original,read_path_destination,scriptpath_copy,scriptpath_listdir,genome,pairing,inpath_design
    return _with_slash(read_path_original),_with_slash(read_path_destination),scriptpath_copy,genome,pairing,_with_slash(inpath_design)

def filetransfer_ListDir(read_path_original):
    
    global project_name
    global res_dir
    
    dirfileset = ['empty']
    
    if os.path.exists(res_dir+project_name+"/log/output_copyFastq.txt") & os.path.exists(res_dir+project_name+"/log/error_copyFastq.txt"):
        os.remove(res_dir+project_name+"/log/output_copyFastq.txt")
        os.remove(res_dir+project_name+"/log/error_copyFastq.txt")
    
    try:
        print("Here's the list of files in the original folder:")
        print("Index")
        listori = pd.read_csv(res_dir+project_name+"/log/output_listFastq.txt",header=None)
        listori = listori[listori[0].str.endswith('fastq.gz')]
        print(listori)

        dirfileset = read_path_original + listori[listori[0].str.endswith('fastq.gz')]
    except OSError:
        print("Access to view files in original directory is still pending")
    
    return dirfileset[0]

def filetransfer_PrepDirect():
    
    read_path_destination = _saved_or_prompt("read_path_destination",
                                             "Specify the path to fastq folder used for QC:",
                                             default=res_dir+project_name+"/data/fastq/")
    _save_config_updates(read_path_destination=read_path_destination)
    return _with_slash(read_path_destination)

def filetransfer_Copy(read_path_original,scriptpath_copy):
    
    global project_name
    global res_dir
    
    if os.path.exists(res_dir+project_name+"/data/fastq") :
        shutil.rmtree(res_dir+project_name+"/data/fastq")
    
    jobid = []

    stderr = "-e "+res_dir+project_name+"/log/error_copyFastq.txt"
    stdout = "-o "+res_dir+project_name+"/log/output_copyFastq.txt"
    command = "sbatch "+stderr+" "+stdout+" "+scriptpath_copy+" "+read_path_original+" "+res_dir+project_name+"/data/fastq"+" "+project_name
    #command = "source "+scriptpath_copy+" "+read_path_original+" "+res_dir+project_name+"/data/fastq"+" "+project_name
    job = os.popen(command).read().splitlines()
    print(job[0])
    #print(job[1])
    jobid.append(job[0].split(' ')[3])
    #jobid.append(job[1].split(' ')[2])
    
    return jobid

def filetransfer_ListDest(directory):
    
    global project_name
    global res_dir
    
    print("Here's the list of contents:")
    print("Index")
    dirlist = pd.Series(os.listdir(directory))
    
    dirlist = dirlist[dirlist.str.endswith('fastq.gz')]
    print(dirlist)
    
    dirfileset = directory + dirlist
    
    rmhidden = [shutil.rmtree(f) for f in os.listdir(res_dir+project_name+"/data/fastq") if f.startswith(".")]
    
    return dirfileset

def filetransfer_Convert(directory,inpath_design):
    
    des=pd.read_table(inpath_design+"/design_matrix.txt")
    filename=des.iloc[:,len(des.columns)-1]

    dirlist = pd.Series(os.listdir(directory))    
    dirlist = dirlist[dirlist.str.endswith('fastq.gz')]
    dirlist.index = range(len(dirlist))
    
    for i in range(len(dirlist)):
        for j in range(len(filename)):
            if dirlist.iloc[i] in filename.iloc[j]:
                #newname=des.iloc[j,0]+re.sub(r'^.*?_R', '_R', dirlist[i])
                #os.rename(directory+dirlist[i],directory+newname)
                if dirlist.str.contains("_R1_")[i]:
                    newname=des.iloc[j,0]+re.sub(r'^.*?_R1', '_R1', dirlist[i])
                    os.rename(directory+dirlist[i],directory+newname)
                elif dirlist.str.contains("_R2_")[i]:
                    newname=des.iloc[j,0]+re.sub(r'^.*?_R2', '_R2', dirlist[i])
                    os.rename(directory+dirlist[i],directory+newname)
     
    print("Here's the list of name-converted read files:")
    print("Index")
    dirlist = pd.Series(os.listdir(directory))
    
    dirlist = dirlist[dirlist.str.endswith('fastq.gz')]
    print(dirlist)
    
    dirfileset = directory + dirlist
    
    return dirfileset

def fastqc_Prep(directory):
    
    global project_name
    global res_dir
    
    if os.path.exists(res_dir+project_name+"/log/output_fastQC.txt") & os.path.exists(res_dir+project_name+"/log/error_fastQC.txt"):
        os.remove(res_dir+project_name+"/log/output_fastQC.txt")
        os.remove(res_dir+project_name+"/log/error_fastQC.txt")
    
    folder_fastqc = "fastqc"
    print("========================================")
    print("If you have trimmed the adapters with cutadapt prior, do you want to use these trimmed reads instead?:(y/n)")
    usetrim = input()
    if usetrim == 'y':
        directory = res_dir+project_name+"/data/cutadapt/"
        folder_fastqc = "fastqc_cutadapt"
    print("========================================")
    
    readlist = pd.Series(os.listdir(directory))
    readlist = readlist[readlist.str.endswith('fastq.gz')]
    
    outdir_fastqc = res_dir+project_name+"/data/"+folder_fastqc+"/"
    os.makedirs(outdir_fastqc,exist_ok=True)
    
    print("FastQC results will be stored in "+res_dir+project_name+"/data/"+folder_fastqc+"/")
    
    scriptpath_fastqc = '../scripts_DoNotTouch/FastQC/qsub_fastqc.sh'

    return readlist,directory,outdir_fastqc,scriptpath_fastqc

def fastqc_PrepDirect():
    
    read_path_destination = _saved_or_prompt("read_path_destination",
                                             "Specify the path to fastq folder used for QC:",
                                             default=res_dir+project_name+"/data/fastq/")
    _save_config_updates(read_path_destination=read_path_destination)
    return _with_slash(read_path_destination)

def fastqc_RunQC(readlist,outdir_fastqc,read_path_destination,scriptpath_fastqc):
            
    global project_name
    global res_dir
    
    jobid = []
    for file in readlist:
        stderr = "-e "+res_dir+project_name+"/log/error_fastQC.txt"
        stdout = "-o "+res_dir+project_name+"/log/output_fastQC.txt"
        command = "sbatch "+stderr+" "+stdout+" "+scriptpath_fastqc+" "+read_path_destination+file+" "+outdir_fastqc+"/."+" "+project_name
        #command = "source "+scriptpath_fastqc+" "+read_path_destination+file+" "+outdir_fastqc+"/."+" "+project_name 
        job = os.popen(command).read().splitlines()
        print(job[0])
        #print(job[1])

        jobid.append(job[0].split(' ')[3])
        #jobid.append(job[1].split(' ')[2])
    
    return jobid
    
def fastqc_ListDir(outdir_fastqc):
    
    dirlist = pd.Series(os.listdir(outdir_fastqc))
    dirlist = dirlist[dirlist.str.endswith('.html')]
    dirlist.index = range(len(dirlist))
    
    DataFrame(dirlist).to_html(outdir_fastqc+'/QC_list.html')
    imgkit.from_file(outdir_fastqc+'/QC_list.html', outdir_fastqc+'/QC_list.png')
    
    #dir_html = IFrame(outdir_fastqc+'/QC_list.html', width=1000, height=800)
    #dir_html = HTML(open(outdir_fastqc+'/QC_list.html').read())
    dir_html = Image(outdir_fastqc+'/QC_list.png')
    os.remove(outdir_fastqc+'/QC_list.png')
    
    return dir_html

def fastqc_Visualization(outdir_fastqc):

    dirlist = pd.Series(os.listdir(outdir_fastqc))
    dirlist = dirlist[dirlist.str.endswith('.html')]
    dirlist.index = range(len(dirlist))
    #print(dirlist)
    
    print("Specify index to visualize HTML file:(e.g 0)")
    index_files = int(input())    
    
    file = dirlist[index_files]
    options = {
    'format': 'png',
    'width': 1500,  # adjust as needed
    'height': 8000  # large enough to capture full content
    }
    imgkit.from_file(outdir_fastqc+file, outdir_fastqc+file+'.png',options=options)
    
    #qc = IFrame(outdir_fastqc+file, width=1000, height=800)
    #qc = HTML(open(outdir_fastqc+file).read())
    qc = Image(outdir_fastqc+file+'.png')
    os.remove(outdir_fastqc+file+'.png')
    
    return qc

def cutadapt_Prep(directory,pairing):
    
    global project_name
    global res_dir
    
    if os.path.exists(res_dir+project_name+"/log/output_cutadapt.txt") & os.path.exists(res_dir+project_name+"/log/error_cutadapt.txt"):
        os.remove(res_dir+project_name+"/log/output_cutadapt.txt")
        os.remove(res_dir+project_name+"/log/error_cutadapt.txt")
    
    readlist = pd.Series(os.listdir(directory))
    readlist = readlist[readlist.str.endswith('fastq.gz')]
    
    prefix = readlist.str.replace('_R1_001.fastq.gz','',regex=False).str.replace('_R2_001.fastq.gz','',regex=False).unique()
    
    outdir_cutadapt = res_dir+project_name+"/data/cutadapt/"
    os.makedirs(outdir_cutadapt,exist_ok=True)
    
    print("Trimmed reads results will be stored in "+res_dir+project_name+"/data/cutadapt/")
    
    if pairing == "y":
        scriptpath_cutadapt = '../scripts_DoNotTouch/cutadapt_PE/qsub_cutadapt_PE.sh'
        read1_list = directory+'/'+prefix+'_R1_001.fastq.gz'
        read2_list = directory +'/'+prefix+'_R2_001.fastq.gz'
        trimmed1_list = outdir_cutadapt+'/'+prefix+'_R1_001.fastq.gz'
        trimmed2_list = outdir_cutadapt+'/'+prefix+'_R2_001.fastq.gz'
    else:
        scriptpath_cutadapt = '../scripts_DoNotTouch/cutadapt_SE/qsub_cutadapt_SE.sh'
        read1_list = directory+'/'+prefix+'_R1_001.fastq.gz'
        read2_list = directory +'/'+prefix+'_R2_001.fastq.gz'
        trimmed1_list = outdir_cutadapt+'/'+prefix+'_R1_001.fastq.gz'
        trimmed2_list = outdir_cutadapt+'/'+prefix+'_R2_001.fastq.gz'
        
    print("========================================")
    print("Specify the adapter for R1/read1:")
    print("AGATCGGAAGAGCACACGTCTGAACTCCAGTCA for Illumina Universal TruSeq RNA")
    print("CTGTCTCTTATACACATCTCCGAGCCCACGAGAC for Nextera Transposase ATAC")
    print("TGGAATTCTCGG for Illumina Small RNA 3' ")
    print("GATCGTCGGACT for Illumina Small RNA 5' ")
    adapter = input()
    print("========================================")
    print("Specify the adapter for R2/read2:")
    print("AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT for Illumina Universal TruSeq RNA")
    print("CTGTCTCTTATACACATCTGACGCTGCCGACGA for Nextera Transposase ATAC")
    print("TGGAATTCTCGG for Illumina Small RNA 3' ")
    print("GATCGTCGGACT for Illumina Small RNA 5' ")
    adapter2 = input()
    print("========================================")
    print("Specify minimum length after trimming (default 20):")
    minlen = input()

    return adapter,adapter2,minlen,read1_list,read2_list,trimmed1_list,trimmed2_list,outdir_cutadapt,scriptpath_cutadapt

def cutadapt_PrepDirect():
    
    read_path_destination = _saved_or_prompt("read_path_destination",
                                             "Specify the path to fastq folder used for adapter trimming:",
                                             default=res_dir+project_name+"/data/fastq/")
    _save_config_updates(read_path_destination=read_path_destination)
    return _with_slash(read_path_destination)

def cutadapt_RunTrimming(adapter,adapter2,minlen,read1_list,read2_list,trimmed1_list,trimmed2_list,scriptpath_cutadapt):
            
    global project_name
    global res_dir
    
    jobid = []
    for i in range(len(read1_list)):
        stderr = "-e "+res_dir+project_name+"/log/error_cutadapt.txt"
        stdout = "-o "+res_dir+project_name+"/log/output_cutadapt.txt"
        command = "sbatch "+stderr+" "+stdout+" "+scriptpath_cutadapt+" "+minlen+" "+adapter+" "+adapter2+" "+trimmed1_list[i]+" "+trimmed2_list[i]+" "+read1_list[i]+" "+read2_list[i]+" "+project_name
        #command = "source "+scriptpath_cutadapt+" "+minlen+" "+adapter+" "+adapter2+" "+trimmed1_list[i]+" "+trimmed2_list[i]+" "+read1_list[i]+" "+read2_list[i]+" "+project_name 
        job = os.popen(command).read().splitlines()
        print(job[0])
        #print(job[1])

        jobid.append(job[0].split(' ')[3])
        #jobid.append(job[1].split(' ')[2])
    
    return jobid

def bowtie2_Prep(genome,pairing,read_dir,inpath_design):
        
    global project_name
    global res_dir
    
    if os.path.exists(res_dir+project_name+"/log/output_bowtie2.txt") & os.path.exists(res_dir+project_name+"/log/error_bowtie2.txt"):
        os.remove(res_dir+project_name+"/log/output_bowtie2.txt")
        os.remove(res_dir+project_name+"/log/error_bowtie2.txt")
    
    print("========================================")
    print("If you have trimmed the adapters with cutadapt prior, do you want to use these trimmed reads instead?:(y/n)")
    usetrim = input()
    if usetrim == 'y':
        read_dir = res_dir+project_name+"/data/cutadapt/"
    print("========================================")

    des = pd.read_table(inpath_design+"/design_matrix.txt")
    prefix = des.iloc[:,0]
    prefix = pd.Series(prefix)
    prefix_filename = des.iloc[:,len(des.columns)-1]   
    prefix_filename = prefix_filename.str.replace('_R1_001.fastq.gz','',regex=False)
    prefix_filename = [x.split(",")[0] if "," in x else x for x in prefix_filename]
    prefix_filename = pd.Series(prefix_filename)
    
    #prefix = pd.Series(os.listdir(read_dir))
    #prefix = prefix[prefix.str.endswith('fastq.gz')]
    #prefix = prefix.str.replace('_R1_001.fastq.gz','',regex=False).str.replace('_R2_001.fastq.gz','',regex=False).unique()
    
    out_dir = res_dir+project_name+"/data/bowtie2/"
   
    for i in range(len(prefix)):
        os.makedirs(out_dir+prefix[i],exist_ok=True)

    print("Bowtie2 alignment results will be stored in "+res_dir+project_name+"/data/bowtie2/")
    
    resources = chip_genome_resources(genome)
    effgenomesize = resources["effective_genome_size"]
    chromsize = resources["chrom_sizes"]
    genome_index_path = resources["bowtie2_index"]
    
    #read1_list = read_dir+'/'+prefix+'_R1_001.fastq.gz'
    #read2_list = read_dir+'/'+prefix+'_R2_001.fastq.gz'
    #out_prefix_list = out_dir+prefix+'/'+prefix

    read1_list = read_dir+'/'+prefix_filename+'_R1_001.fastq.gz'
    read2_list = read_dir+'/'+prefix_filename+'_R2_001.fastq.gz'
    out_prefix_list = out_dir+prefix+'/'+prefix
    
    if pairing == 'y':
        scriptpath_bowtie2 = '../scripts_DoNotTouch/bowtie2/qsub_bowtie2_chip_PE.sh'
    else:
        scriptpath_bowtie2 = '../scripts_DoNotTouch/bowtie2/qsub_bowtie2_chip_SE.sh'

    _save_config_updates(genome=genome, genome_version=resources["genome_version"], pairing=pairing, read_path_destination=read_dir, inpath_design=inpath_design, out_dir_bowtie2=out_dir)
    return genome_index_path,read1_list,read2_list,out_prefix_list,out_dir,effgenomesize,chromsize,scriptpath_bowtie2

def bowtie2_PrepDirect():
    
    genome = _saved_or_prompt("genome", "Specify genome:(e.g human, mouse, etc)")
    pairing = _saved_or_prompt("pairing", "Are the reads paired-end:(e.g y/n)")
    read_path_destination = _saved_or_prompt("read_path_destination",
                                             "Specify the path to fastq folder used for alignment:",
                                             default=res_dir+project_name+"/data/fastq/")
    _save_config_updates(genome=genome, pairing=pairing, read_path_destination=read_path_destination)
    return genome,pairing,_with_slash(read_path_destination)

def bowtie2_RunAlignment(genome_index_path,read1_list,read2_list,out_prefix_list,out_dir,effgenomesize,chromsize,scriptpath_bowtie2):
        
    global project_name
    global res_dir
    
    cmd_dir = "cat > "+res_dir+project_name+"/log/error_bowtie2.txt"
    cmd_dir_run = os.popen(cmd_dir)
    
    jobid = []
    for i in range(len(out_prefix_list)):
        stderr = "-e "+out_prefix_list[i]+"Log.final.out"
        stdout = "-o "+res_dir+project_name+"/log/output_bowtie2.txt"
        command = "sbatch "+stderr+" "+stdout+" "+scriptpath_bowtie2+" "+out_prefix_list[i]+" "+genome_index_path+" "+read1_list[i]+" "+read2_list[i]+" "+effgenomesize+" "+chromsize+" "+project_name
        #command = "source "+scriptpath_bowtie2+" "+out_prefix_list[i]+" "+genome_index_path+" "+read1_list[i]+" "+read2_list[i]+" "+effgenomesize+" "+chromsize+" "+project_name
        #job = os.popen(command).read().strip().splitlines()
        job = os.popen(command).read().splitlines()
        print(job[0])
        #print(job[1])

        jobid.append(job[0].split(' ')[3])
        #jobid.append(job[1].split(' ')[2])
    
    return jobid

def bowtie2_ListDir(directory):
    
    global project_name
    global res_dir
    
    bowtie2logdir = res_dir+project_name+"/data/bowtie2_summary/"
    os.makedirs(bowtie2logdir,exist_ok=True)
    
    dirlist = pd.Series(os.listdir(directory))
    
    i = 0

    for file in dirlist:
        i += 1
        
        logfile = directory+file+"/"+file+"Log.final.out"

        log_df = pd.read_csv(logfile,skiprows=0,nrows=6)
        log_raw = log_df.rename({log_df.columns[0]:file},axis='columns')
        
        if i == 1 :
            log_matrix = log_raw
        else :
            log_matrix = pd.concat([log_matrix,log_raw],axis=1)

    log_matrix.to_csv(bowtie2logdir+'summary_matrix.txt',sep='\t')        
    
    return log_matrix

def macs2_Prep(genome,out_dir,pairing,inpath_design):
    
    global project_name
    global res_dir
    
    if os.path.exists(res_dir+project_name+"/log/output_macs2.txt") & os.path.exists(res_dir+project_name+"/log/error_macs2.txt"):
        os.remove(res_dir+project_name+"/log/output_macs2.txt")
        os.remove(res_dir+project_name+"/log/error_macs2.txt")
    
    design = pd.read_table(inpath_design+'/design_matrix.txt',index_col=0)
    prefix = pd.Series(design.index)
    #prefix = pd.Series(os.listdir(os.path.expanduser(out_dir)))
    
    macs2_dir = res_dir+project_name+"/data/macs2/"
   
    for i in range(len(prefix)):
        os.makedirs(macs2_dir+prefix[i],exist_ok=True)
    
    resources = chip_genome_resources(genome)
    homerspecies = resources["homer_genome"]
    genomesize = resources["macs2_genome_size"]
    chromsize = resources["chrom_sizes"]
    anno_onlyChrNoMito = resources["tss_bed"]
    
    scriptpath_macs2 = '../scripts_DoNotTouch/MACS2/qsub_macs2_chip_SE.sh'

    print("========================================")
    print("Remove all kinds of read duplicates:(e.g y/n)")
    removeDup = input()
    print("========================================")
    if removeDup == "y":
        bed_list = out_dir+prefix+'/'+prefix+'Aligned.sortedByCoord_removeDup.out.bam'
    else:
        bed_list = out_dir+prefix+'/'+prefix+'Aligned.sortedByCoord.out.bam'
    
    macs2_prefix_list = macs2_dir+prefix+'/'

    _save_config_updates(genome=genome, genome_version=resources["genome_version"], pairing=pairing, inpath_design=inpath_design, out_dir_bowtie2=out_dir, out_peak_macs2=macs2_dir, removeDup=removeDup)
    return scriptpath_macs2,genomesize,chromsize,bed_list,macs2_prefix_list,prefix,anno_onlyChrNoMito,macs2_dir,homerspecies

def macs2_PrepDirect():
    
    genome = _saved_or_prompt("genome", "Specify genome:(e.g human, mouse, etc)")
    pairing = _saved_or_prompt("pairing", "Are the reads paired-end:(e.g y/n)")
    out_dir = _saved_or_prompt("out_dir_bowtie2",
                               "Specify the path to alignment folder used for peak calling:",
                               default=res_dir+project_name+"/data/bowtie2/")
    inpath_design = _saved_or_prompt("inpath_design",
                                     "Specify the path to design_matrix.txt:",
                                     example=example_directory("chip", "manifest"))
    _save_config_updates(genome=genome, pairing=pairing, out_dir_bowtie2=out_dir, inpath_design=inpath_design)
    return genome,pairing,_with_slash(out_dir),_with_slash(inpath_design)

def macs2_RunPeakCalling(scriptpath_macs2,genomesize,chromsize,bed_list,macs2_prefix_list,prefix,anno_onlyChrNoMito,inpath_design,homerspecies,out_dir):
     
    global project_name
    global res_dir
    
    ####### Resolve each ChIP target to its explicit matched input #####
    design = pd.read_table(inpath_design+'/design_matrix.txt',index_col=0)
    design.index = design.index.astype(str)
    bam_by_sample = dict(zip(prefix.astype(str), bed_list.astype(str)))
    out_by_sample = dict(zip(prefix.astype(str), macs2_prefix_list.astype(str)))
    if {'reference', 'control_sample'}.issubset(design.columns):
        reference_values = design['reference'].astype(str).str.strip().str.lower()
        target_names = list(design.index[reference_values == 'chip'].astype(str))
        control_names = [str(design.loc[sample, 'control_sample']).strip() for sample in target_names]
        invalid = [sample for sample, control in zip(target_names, control_names)
                   if not control or control not in design.index or str(design.loc[control, 'reference']).strip().lower() != 'input']
        if invalid:
            raise ValueError("Every ChIP target needs a valid reference=input control_sample: "+", ".join(invalid))
    else:
        print("========================================")
        print("Which design value identifies input controls? (e.g. input)")
        refcond = input().strip()
        print("Which design value identifies ChIP targets? (e.g. chip)")
        compared = input().strip()
        _save_config_updates(refcond=refcond, compared=compared)
        control_candidates = list(design[design.isin([refcond]).any(axis=1)].index.astype(str))
        target_names = list(design[design.isin([compared]).any(axis=1)].index.astype(str))
        if len(control_candidates) != len(target_names):
            raise ValueError("Legacy ChIP/input matching requires equal target and input counts. Add control_sample for explicit matching.")
        control_names = control_candidates

    missing_bams = [sample for sample in target_names+control_names if sample not in bam_by_sample or not os.path.isfile(bam_by_sample[sample])]
    if missing_bams:
        raise FileNotFoundError("Missing ChIP/input BAMs: "+", ".join(sorted(set(missing_bams))))

    input_format = "BAMPE" if str(_config_value("pairing", "n")).lower() == "y" else "BAM"
    runner = '../scripts_DoNotTouch/MACS2/macs2_chip_SE.sh'
    
    jobid = []
    for sample, control in zip(target_names, control_names):
        stderr = "-e "+res_dir+project_name+"/log/error_macs2.txt"
        stdout = "-o "+res_dir+project_name+"/log/output_macs2.txt"
        command = "sbatch "+stderr+" "+stdout+" "+scriptpath_macs2+" "+sample+" "+bam_by_sample[sample]+" "+bam_by_sample[control]+" "+input_format+" "+genomesize+" 0.01 narrow "+out_by_sample[sample]+" "+runner
        job = os.popen(command).read().splitlines()
        if not job:
            raise RuntimeError("MACS2 sbatch returned no response for "+sample)
        print(job[0])
        jobid.append(job[0].split(' ')[3])
    
    return jobid

def macs2_PeakList():
    
    global project_name
    global res_dir
    
    outpath = res_dir+project_name+"/data/macs2/"
    dirlist = DataFrame(pd.Series(os.listdir(outpath)))
    dirlist.index = range(len(dirlist))
    print(dirlist)
    
    print("========================================")
    print("Specify index to visualize insert size frequency:(e.g 0)")
    index_files = int(input())    
    
    file = dirlist.loc[index_files,0]
    
    #peaklist = pd.read_table(outpath+"/"+file+"/"+file+"_peaks.xls",header=0,index_col=0,comment='#',engine='python')
    peaklist = pd.read_table(outpath+"/"+file+"/"+file+"_peaks_annotated.txt",header=0,index_col=0,comment='#',engine='python')
    
    return peaklist

def homer_PrepDirect():
    
    genome = _saved_or_prompt("genome", "Specify genome:(e.g human, mouse, etc)")
    out_dir = _saved_or_prompt("out_dir_bowtie2",
                               "Specify the path to alignment folder used for peak calling:",
                               default=res_dir+project_name+"/data/bowtie2/")
    inpath_design = _saved_or_prompt("inpath_design",
                                     "Specify the path to folder containing design_matrix.txt used for DE:",
                                     example=example_directory("chip", "manifest"))
    _save_config_updates(genome=genome, out_dir_bowtie2=out_dir, inpath_design=inpath_design)
    return genome,_with_slash(out_dir),_with_slash(inpath_design)

def homer_Prep(genome,out_dir,inpath_design):
        
    global project_name
    global res_dir
    
    if os.path.exists(res_dir+project_name+"/log/output_homer_annotag.txt") & os.path.exists(res_dir+project_name+"/log/error_homer_annotag.txt"):
        os.remove(res_dir+project_name+"/log/output_homer_annotag.txt")
        os.remove(res_dir+project_name+"/log/error_homer_annotag.txt")
    if os.path.exists(res_dir+project_name+"/log/output_homer_diffpeak.txt") & os.path.exists(res_dir+project_name+"/log/error_homer_diffpeak.txt"):
        os.remove(res_dir+project_name+"/log/output_homer_diffpeak.txt")
        os.remove(res_dir+project_name+"/log/error_homer_diffpeak.txt")
    
    resources = chip_genome_resources(genome)
    genome_homer = resources["homer_genome"]
    
    design = pd.read_table(inpath_design+'/design_matrix.txt',index_col=0)
    design = design.iloc[:,:len(design.columns)-1]
    
    print("========================================")
    print("Here's the list of phenotypes/conditions/experiments")
    design_var=[]
    for i in range(len(design.columns)):
        design_var.append(design.columns[i])
        print(design.columns[i]+':')
        print(set(design.iloc[:,i]))
    
    print("========================================")
    print("Which phenotype/condition/replicate/batch should be the reference/baseline?(e.g control)")
    refcond = input()
    
    print("========================================")
    print("Which phenotype/condition/replicate/batch to compare?(e.g treated)")
    compared = input()
    
    refcond_full = design[design.isin(['refcond']).any(axis=1)].index
    refcond_list = ""
    for i in range(len(refcond_full)):
        if i == 0:
            refcond_list += refcond_full[i]
        else:
            refcond_list += " "+refcond_full[i]
        
    compared_full = design[design.isin(['compared']).any(axis=1)].index
    compared_list = ""
    for i in range(len(compared_full)):
        if i == 0:
            compared_list += compared_full[i]
        else:
            compared_list += " "+compared_full[i]
    
    prefix = pd.Series(os.listdir(out_dir))
    
    out_dir_anno = res_dir+project_name+"/data/MACS2/"
    out_dir_tag = res_dir+project_name+"/data/homer/"
   
    for i in range(len(prefix)):
        os.makedirs(out_dir_tag+'/'+prefix[i],exist_ok=True)

    print("========================================")
    print("Homer tag results will be stored in "+res_dir+project_name+"/data/homer/")
    
    out_prefix_bowtie2_list = out_dir+'/'+prefix+'/'+prefix
    out_prefix_anno_list = out_dir_anno+'/'+prefix+'/'+prefix
    out_prefix_tag_list = out_dir_tag+'/'+prefix+'/'
    
    scriptpath_homer_annotag = '../scripts_DoNotTouch/Homer/qsub_homer_annotag.sh'
    scriptpath_homer_diffpeak = '../scripts_DoNotTouch/Homer/qsub_homer_diffpeak.sh'

    _save_config_updates(genome=genome, inpath_design=inpath_design, out_dir_bowtie2=out_dir, outpath_homer=out_dir_tag, refcond=refcond, compared=compared)
    return genome_homer,out_dir_tag,out_prefix_bowtie2_list,out_prefix_anno_list,out_prefix_tag_list,prefix,scriptpath_homer_annotag,scriptpath_homer_diffpeak,refcond,compared,refcond_list,compared_list

def homer_RunAnnoTag(genome_homer,out_prefix_bowtie2_list,out_prefix_anno_list,out_prefix_tag_list,scriptpath_homer_annotag):
     
    global project_name
    global res_dir
    
    jobid = []
    for i in range(len(bed_list)):
        stderr = "-e "+res_dir+project_name+"/log/error_homer_annotag.txt"
        stdout = "-o "+res_dir+project_name+"/log/output_homer_annotag.txt"
        command = "sbatch "+stderr+" "+stdout+" "+scriptpath_homer_annotag+" "+out_prefix_bowtie2_list[i]+" "+out_prefix_tag_list[i]+" "+out_prefix_anno_list[i]+" "+genome_homer+" "+project_name
        #command = "source "+scriptpath_homer_annotag+" "+out_prefix_bowtie2_list[i]+" "+out_prefix_tag_list[i]+" "+out_prefix_anno_list[i]+" "+genome_homer+" "+project_name
        #job = os.popen(command).read().strip().splitlines()
        job = os.popen(command).read().splitlines()
        print(job[0])
        #print(job[1])

        jobid.append(job[0].split(' ')[3])
        #jobid.append(job[1].split(' ')[2])
    
    return jobid

def homer_RunDiffPeak(genome_homer,out_dir_tag,scriptpath_homer_diffpeak,refcond,compared,refcond_list,compared_list):
     
    global project_name
    global res_dir
    
    jobid = []
    stderr = "-e "+res_dir+project_name+"/log/error_homer_diffpeak.txt"
    stdout = "-o "+res_dir+project_name+"/log/output_homer_diffpeak.txt"
    command = "sbatch "+stderr+" "+stdout+" "+scriptpath_homer_diffpeak+" "+out_dir_tag+" "+refcond_list+" "+compared_list+" "+genome_homer+" "+refcond+" "+compared+" "+project_name
    #command = "source "+scriptpath_homer_diffpeak+" "+out_dir_tag+" "+refcond_list+" "+compared_list+" "+genome_homer+" "+refcond+" "+compared+" "+project_name
    #job = os.popen(command).read().strip().splitlines()
    job = os.popen(command).read().splitlines()
    print(job[0])
    #print(job[1])

    jobid.append(job[0].split(' ')[3])
    #jobid.append(job[1].split(' ')[2])

    return jobid
    
def visualization_PrepDirect():
    
    genome = _saved_or_prompt("genome", "Specify genome:(e.g human, mouse, etc)")
    out_peak = _saved_or_prompt("out_peak_macs2",
                                "Specify the path to MACS2/BED folder from peak calling:",
                                default=res_dir+project_name+"/data/macs2/")
    _save_config_updates(genome=genome, out_peak_macs2=out_peak)
    return genome,_with_slash(out_peak)
    
def visualization_Prep(genome,out_peak):

    global res_dir
    
    if os.path.exists(res_dir+project_name+"/log/output_genomeTracks.txt") & os.path.exists(res_dir+project_name+"/log/error_genomeTracks.txt"):
        os.remove(res_dir+project_name+"/log/output_genomeTracks.txt")
        os.remove(res_dir+project_name+"/log/error_genomeTracks.txt")
    
    print("========================================")
    print("Specify which genome region to plot tracks:(e.g chr1:2700000-2800000)")
    region = input()
    print("========================================")
    
    prefix = pd.Series(os.listdir(os.path.expanduser(out_peak)))

    macs2_prefix_list = out_peak+'/'+prefix+'/'
    
    tracks_dir = res_dir+project_name+"/data/genomeTracks/"
    os.makedirs(tracks_dir,exist_ok=True)
    
    scriptpath_tracks = '../scripts_DoNotTouch/genomeTracks/qsub_genomeTracks.sh'
    
    resources = chip_genome_resources(genome)
    genome_index_path = resources["gtf"]
    
    _save_config_updates(genome=genome, out_peak_macs2=out_peak, tracks_dir=tracks_dir)
    return genome_index_path,scriptpath_tracks,tracks_dir,macs2_prefix_list,region
    
def visualization_MakeTracks(genome_index_path,scriptpath_tracks,tracks_dir,macs2_prefix_list,region):
    
    peak_list = ""
    for i in range(len(macs2_prefix_list)):
        if i == 0:
            peak_list += macs2_prefix_list[i]
        else:
            peak_list += " "+macs2_prefix_list[i]
    
    jobid = []
    command = "source "+scriptpath_tracks+" "+genome_index_path+" "+peak_list+" "+tracks_dir+" "+region+" "+project_name
    #job = os.popen(command).read().strip().splitlines()
    job = os.popen(command).read().splitlines()
    print(job[1])
    jobid.append(job[1].split(' ')[2])
    
    return jobid

def visualization_PlotTracks(tracks_dir):

    #trackplot = IFrame(tracks_dir+"/"+"genomeTracks.png", width=800, height=800)
    #trackplot = HTML(open(tracks_dir+"/"+"genomeTracks.png").read())
    trackplot = Image(tracks_dir+"/"+"genomeTracks.png")
    
    return trackplot

def visualization_PlotHeatmap(out_peak):

    dirlist = DataFrame(pd.Series(os.listdir(out_peak)))
    dirlist.index = range(len(dirlist))
    print(dirlist)
    
    print("========================================")
    print("Specify index to visualize peak heatmap:(e.g 0)")
    index_files = int(input())    
    
    file = dirlist.loc[index_files,0]
    
    #heatplot = IFrame(out_peak+"/"+file+"/"+file+"_heatmap_TSS.png", width=800, height=800)
    #heatplot = HTML(open(out_peak+"/"+file+"/"+file+"_heatmap_TSS.png").read())
    heatplot = Image(out_peak+"/"+file+"/"+file+"_heatmap_TSS.png")
    
    return heatplot
    
