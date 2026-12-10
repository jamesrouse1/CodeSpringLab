import config_store
from example_data import example_directory
import types
import pandas as pd
import os
import time
import re
import importlib
import shlex
import socket
import subprocess
import glob
import signal
import urllib.parse
import urllib.request
try:
    from IPython.display import IFrame,clear_output,HTML,Image
except ImportError:
    IFrame = clear_output = HTML = Image = None
import shutil
import gzip
try:
    import seaborn as sns
except ImportError:
    sns = None
import matplotlib.pyplot as plt
from pandas import DataFrame
import gseapy as gp
from gseapy import GSEA,dotplot,heatmap
try:
    import imgkit
except ImportError:
    imgkit = None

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

project_name=getattr(config, 'project_name', 'example_dataset')
param=getattr(config, 'parameters_exist', 'n')
res_dir=getattr(config, 'results_directory', '../../csl_results/')


CONFIG_KEYS = config_store.CONFIG_KEYS

def _analysis_type():
    return config_store.infer_analysis_type('rna')

def _config_path():
    return os.path.join(os.path.dirname(os.path.abspath(__file__)), "config.py")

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

def _design_matrix_path(path):
    path = _as_config_dir(path)
    if len(path) == 0:
        return ""
    if path.endswith("design_matrix.txt"):
        return path
    return os.path.join(path, "design_matrix.txt")

def _config_snapshot():
    values = {}
    for key in CONFIG_KEYS:
        if hasattr(config, key):
            values[key] = getattr(config, key)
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

    for required_key in ["project_name", "parameters_exist", "results_directory"]:
        values.setdefault(required_key, _config_value(required_key, ""))

    ordered_keys = [key for key in CONFIG_KEYS if key in values]
    ordered_keys += sorted([key for key in values if key not in ordered_keys])

    config_store.save_config_values(values, analysis_type=_analysis_type())

    importlib.invalidate_caches()
    cfg = _load_config_module()
    project_name = getattr(cfg, "project_name", project_name)
    param = getattr(cfg, "parameters_exist", param)
    res_dir = getattr(cfg, "results_directory", res_dir)
    return cfg

def _saved_or_prompt(key, prompt, default="", example=None, normalize_dir=False, allow_blank=False):
    value = _config_value(key, default)
    if value is not None and len(str(value).strip()) > 0:
        value = str(value).strip()
        print("Using saved "+key+": "+value)
        return _with_slash(value) if normalize_dir else value

    print("========================================")
    print(prompt)
    if example is not None:
        print("\033[91m"+"If you want to use our example dataset, use:"+"\x1b[0m")
        print("\033[94m"+example+"\x1b[0m")
    value = input().strip()
    if len(value) == 0 and not allow_blank:
        value = default
    value = os.path.expanduser(value)
    _save_config_updates(**{key: value})
    return _with_slash(value) if normalize_dir else value

def _default_data_dir():
    return os.path.abspath(os.path.expanduser(os.path.join(res_dir, project_name, "data")))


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


def _maybe_launch_results_explorer_from_setup():

    global project_name
    global res_dir

    print("==================================")
    print("Have you already run the analysis and only want to launch the RNA-Seq Results Explorer? (y/n)")
    jump = input().strip().lower()
    if not jump.startswith("y"):
        return None

    default_data_dir = _config_value("visualizer_data_dir", _default_data_dir())
    default_data_dir = os.path.abspath(os.path.expanduser(default_data_dir))
    default_design = _design_matrix_path(_config_value("inpath_design", ""))
    if len(default_design) > 0:
        default_design = os.path.abspath(os.path.expanduser(default_design))

    data_dir = default_data_dir
    print("Using saved/default visualizer data folder:")
    print(data_dir)

    if len(default_design) > 0:
        design_matrix = default_design
        print("Using saved design matrix path:")
        print(design_matrix)
    else:
        example_design = example_directory("rna", "manifest")
        print("==================================")
        print("Copy the path to design_matrix.txt used for the visualizer:")
        print("\033[91m"+"If you want to use our example dataset, use:"+"\x1b[0m")
        print("\033[94m"+example_design+"\x1b[0m")
        design_matrix = input().strip()
        design_matrix = _design_matrix_path(design_matrix)
        design_matrix = os.path.abspath(os.path.expanduser(design_matrix)) if len(design_matrix) > 0 else design_matrix

    _save_config_updates(visualizer_data_dir=data_dir, inpath_design=os.path.dirname(design_matrix) if len(design_matrix) > 0 else "")

    shiny_dir, outpath_shiny, shiny_config_path = shiny_Prep(data_dir=data_dir, inpath_design=design_matrix)
    _ = shiny_OutsideOneLiner(shiny_dir, shiny_config_path, start_server_here=True)
    print("Results Explorer launch instructions printed above. You can skip the analysis cells below unless you need to rerun them.")

    design_dir = os.path.dirname(design_matrix) if len(design_matrix) > 0 else getattr(config, "inpath_design", "")
    read_path_destination = getattr(config, "read_path_destination", os.path.join(data_dir, "fastq"))
    read_path_original = getattr(config, "read_path_original", read_path_destination)
    genome = getattr(config, "genome", "")
    pairing = getattr(config, "pairing", "")
    scriptpath_copy = getattr(config, "scriptpath_copy", "../scripts_DoNotTouch/fastq/qsub_copy.sh")
    return read_path_original, read_path_destination, scriptpath_copy, genome, pairing, design_dir



def _normalize_yes_no(value):
    value = str(value).strip().lower()
    if value in ["y", "yes", "paired", "pe", "p"]:
        return "y"
    if value in ["n", "no", "single", "single-end", "se", "s"]:
        return "n"
    return value

_RNASEQ_REFERENCE_CATALOG = {
    "human": {
        "human_gencode50": {
            "label": "Human GRCh38 / GENCODE v50",
            "star_index": "/grid/bsr/data/data/utama/genome/human_gencode50/STAR_index",
            "kallisto_index": "/grid/bsr/data/data/utama/genome/human_gencode50/gencode.v50.transcripts.idx",
            "rsem_index": "/grid/bsr/data/data/utama/genome/human_gencode50/rsem_index/rsem",
            "gtf": "/grid/bsr/data/data/utama/genome/human_gencode50/gencode.v50.primary_assembly.annotation.gtf",
            "strand_bed": "/grid/bsr/data/data/utama/genome/human_gencode50/gencode.v50.annotation_forStrandDetect_geneID.bed"
        },
        "human_gencode42": {
            "label": "Human hg38 / GENCODE v42 legacy",
            "star_index": "/grid/bsr/data/data/utama/genome/hg38_p13_gencode/hg38_p13_gencode_rel42_all_starindex",
            "kallisto_index": "/grid/bsr/data/data/utama/genome/hg38_p13_gencode/gencode.v45.transcripts.idx",
            "rsem_index": "/grid/bsr/data/data/utama/genome/human_rsem_index_star_gencode_hg38_p13_rel42_v2.7.2b/human_gencode",
            "gtf": "/grid/bsr/data/data/utama/genome/hg38_p13_gencode/gencode.v42.chr_patch_hapl_scaff.annotation.gtf",
            "strand_bed": "/grid/bsr/data/data/utama/genome/hg38_p13_gencode/gencode.v42.chr_patch_hapl_scaff.annotation_forStrandDetect_geneID.bed"
        }
    },
    "mouse": {
        "mouse_gencodeM39": {
            "label": "Mouse GRCm39 / GENCODE M39",
            "star_index": "/grid/bsr/data/data/utama/genome/mouse_gencodeM39/STAR_index",
            "kallisto_index": "/grid/bsr/data/data/utama/genome/mouse_gencodeM39/gencode.vM39.transcripts.idx",
            "rsem_index": "/grid/bsr/data/data/utama/genome/mouse_gencodeM39/rsem_index/rsem",
            "gtf": "/grid/bsr/data/data/utama/genome/mouse_gencodeM39/gencode.vM39.primary_assembly.annotation.gtf",
            "strand_bed": "/grid/bsr/data/data/utama/genome/mouse_gencodeM39/gencode.vM39.annotation_forStrandDetect_geneID.bed"
        },
        "mouse_gencodeM29": {
            "label": "Mouse GRCm39 / GENCODE M29 legacy",
            "star_index": "/grid/bsr/data/data/utama/genome/GRCm39_M29_gencode/GRCm39_M29_gencode_starindex",
            "kallisto_index": "/grid/bsr/data/data/utama/genome/GRCm39_M29_gencode/gencode.vM29.transcripts.idx",
            "rsem_index": "/grid/bsr/data/data/utama/genome/mouse_rsem_index_star_gencode_GRCm39_M29_v2.7.10a/mouse_gencode",
            "gtf": "/grid/bsr/data/data/utama/genome/GRCm39_M29_gencode/gencode.vM29.annotation.gtf",
            "strand_bed": "/grid/bsr/data/data/utama/genome/GRCm39_M29_gencode/gencode.vM29.annotation_forStrandDetect_geneID.bed"
        }
    }
}

def _genome_species(genome=None):
    genome = str(genome if genome is not None else _config_value("genome", "mouse")).strip().lower()
    if genome in ["human", "mouse"]:
        return genome
    if genome.startswith("human"):
        return "human"
    if genome.startswith("mouse"):
        return "mouse"
    return "mouse"

def _reference_key(genome=None, genome_version=None):
    species = _genome_species(genome)
    key = str(genome_version if genome_version is not None else _config_value("genome_version", "")).strip()
    if key in _RNASEQ_REFERENCE_CATALOG[species]:
        return key
    genome_key = str(genome if genome is not None else _config_value("genome", "")).strip()
    if genome_key in _RNASEQ_REFERENCE_CATALOG[species]:
        return genome_key
    if species == "human":
        return "human_gencode42"
    return "mouse_gencodeM29"

def _rnaseq_reference(genome=None, genome_version=None):
    species = _genome_species(genome)
    key = _reference_key(genome, genome_version)
    ref = dict(_RNASEQ_REFERENCE_CATALOG[species][key])
    ref["species"] = species
    ref["key"] = key
    return ref

def _prompt_genome_reference():
    print("==================================")
    print("Select species:")
    species_list = pd.Series(["human", "mouse"])
    print("Index")
    print(species_list)
    print("==================================")
    print("Specify the index to the species:(e.g 0)")
    print("\033[91m"+"If you want to use our example dataset, type the number"+"\033[94m"+" 1"+"\x1b[0m")
    species = species_list[int(input())]

    refs = _RNASEQ_REFERENCE_CATALOG[species]
    ref_keys = list(refs.keys())
    ref_labels = pd.Series([refs[key]["label"] for key in ref_keys])
    print("==================================")
    print("Select genome/reference version:")
    print("Index")
    print(ref_labels)
    print("==================================")
    print("Specify the index to the genome/reference version:(e.g 0)")
    genome_version = ref_keys[int(input())]
    print("Using reference: "+refs[genome_version]["label"])
    return species, genome_version

def _saved_or_prompt_genome_reference():
    genome = str(_config_value("genome", "")).strip()
    genome_version = str(_config_value("genome_version", "")).strip()
    if len(genome) > 0 and len(genome_version) > 0:
        ref = _rnaseq_reference(genome, genome_version)
        print("Using saved RNA-seq reference: "+ref["label"])
        return ref["species"], ref["key"]
    return _prompt_genome_reference()

_FASTQ_SUFFIXES = [".fastq.gz", ".fq.gz", ".fastq", ".fq"]

def _fastq_files(folder):
    folder = os.path.abspath(os.path.expanduser(str(folder).strip()))
    if not os.path.isdir(folder):
        raise ValueError("FASTQ folder does not exist: "+folder)
    files = sorted([
        f for f in os.listdir(folder)
        if f.lower().endswith(tuple(_FASTQ_SUFFIXES))
    ])
    return files

def _split_fastq_suffix(filename):
    filename = os.path.basename(str(filename).strip())
    lower = filename.lower()
    for suffix in _FASTQ_SUFFIXES:
        if lower.endswith(suffix):
            return filename[:-len(suffix)], filename[-len(suffix):]
    return filename, ""

def _fastq_sample_stem(filename):
    stem, suffix = _split_fastq_suffix(filename)
    stem = re.sub(r"([._-]R)[12]([._-]?\d*)$", "", stem, flags=re.IGNORECASE)
    stem = re.sub(r"([._-])[12]$", "", stem)
    stem = re.sub(r"[^A-Za-z0-9_]+", "_", stem).strip("_")
    return stem or "sample"

def _fastq_read_suffix(filename):
    stem, suffix = _split_fastq_suffix(filename)
    match = re.search(r"([._-]R[12]([._-]?\d*)?|[._-][12])$", stem, flags=re.IGNORECASE)
    if match:
        return match.group(1)+suffix
    return suffix

def _mate_fastq_name(filename, mate):
    stem, suffix = _split_fastq_suffix(filename)
    if str(mate) == "2":
        replacements = [
            (r"([._-]R)1([._-]?\d*)$", r"\g<1>2\2"),
            (r"([._-])1$", r"\g<1>2")
        ]
    else:
        replacements = [
            (r"([._-]R)2([._-]?\d*)$", r"\g<1>1\2"),
            (r"([._-])2$", r"\g<1>1")
        ]
    for pattern, repl in replacements:
        new_stem, n = re.subn(pattern, repl, stem, flags=re.IGNORECASE)
        if n > 0:
            return new_stem+suffix
    return None

def _paired_fastq_rows(files):
    file_set = set(files)
    rows = []
    missing = []
    for r1 in files:
        r2 = _mate_fastq_name(r1, "2")
        if r2 is None:
            continue
        if r2 in file_set:
            rows.append((_fastq_sample_stem(r1), r1+","+r2))
        else:
            missing.append(r1)
    if len(rows) == 0:
        raise ValueError("No paired FASTQ files were detected. Expected read-pair names like sample_R1.fastq.gz/sample_R2.fastq.gz, sample_R1_001.fastq.gz/sample_R2_001.fastq.gz, or sample_1.fq.gz/sample_2.fq.gz.")
    if len(missing) > 0:
        print("\033[91m"+"WARNING: These R1 files did not have matching R2 files and were skipped:"+"\x1b[0m")
        print(pd.Series(missing).to_string(index=False))
    return rows

def _single_fastq_rows(files):
    file_set = set(files)
    keep = []
    for f in files:
        r1 = _mate_fastq_name(f, "1")
        if r1 is not None and r1 in file_set:
            continue
        keep.append(f)
    if len(keep) == 0:
        raise ValueError("No single-end FASTQ files were detected.")
    return [(_fastq_sample_stem(f), f) for f in keep]

def _clean_sample_name(sample):
    sample = re.sub(r"[^A-Za-z0-9_]+", "_", str(sample).strip()).strip("_")
    return sample or "sample"

def _sample_log_args(tool, sample):
    global project_name
    global res_dir
    log_dir = os.path.join(res_dir, project_name, "log")
    os.makedirs(log_dir, exist_ok=True)
    tool = _clean_sample_name(tool)
    sample = _clean_sample_name(sample)
    stdout_path = os.path.join(log_dir, "output_"+tool+"_"+sample+".txt")
    stderr_path = os.path.join(log_dir, "error_"+tool+"_"+sample+".txt")
    open(stdout_path, "w").close()
    open(stderr_path, "w").close()
    return "-e "+stderr_path, "-o "+stdout_path

def _sample_from_path(path):
    base = os.path.basename(os.path.normpath(str(path)))
    for suffix in ["Aligned.sortedByCoord.out.bam", "Aligned.toTranscriptome.out.bam", "_counts.txt", ".genes.results", ".isoforms.results"]:
        if base.endswith(suffix):
            base = base[:-len(suffix)]
    if base.endswith(".fastq.gz"):
        base = _fastq_sample_stem(base)
    return _clean_sample_name(base)

def _unique_sample_name(sample, used_samples):
    sample = _clean_sample_name(sample)
    if sample not in used_samples:
        used_samples[sample] = 1
        return sample
    used_samples[sample] += 1
    unique_sample = sample+"_"+str(used_samples[sample])
    print("\033[91m"+"WARNING: sample name "+sample+" was duplicated; using "+unique_sample+" instead."+"\x1b[0m")
    return unique_sample

def _read_names_from_design_value(value, pairing):
    parts = [x.strip() for x in str(value).split(",") if len(x.strip()) > 0]
    if len(parts) == 0:
        raise ValueError("A design matrix filename entry is blank.")
    read1 = parts[0]
    if pairing == "y":
        if len(parts) > 1:
            read2 = parts[1]
        else:
            read2 = _mate_fastq_name(read1, "2")
            if read2 is None:
                raise ValueError("Could not infer read2 filename from design matrix entry: "+read1)
    else:
        read2 = read1
    return read1, read2

def _read_path_from_name(read_dir, filename, use_trimmed=False):
    filename = str(filename).strip()
    if use_trimmed:
        filename = os.path.basename(filename)
    if os.path.isabs(filename):
        return filename
    return os.path.join(str(read_dir).rstrip("/"), filename)

def _design_fastq_lists(inpath_design, read_dir, pairing, use_trimmed=False):
    design_path = _design_matrix_path(inpath_design)
    des = pd.read_table(design_path)
    filename = des.iloc[:,len(des.columns)-1].astype(str)
    read1_names = []
    read2_names = []
    for value in filename:
        read1, read2 = _read_names_from_design_value(value, pairing)
        read1_names.append(read1)
        read2_names.append(read2)
    read1_list = pd.Series([_read_path_from_name(read_dir, x, use_trimmed=use_trimmed) for x in read1_names])
    read2_list = pd.Series([_read_path_from_name(read_dir, x, use_trimmed=use_trimmed) for x in read2_names])
    return read1_list, read2_list

def _display_design_matrix(design_path):
    des = pd.read_table(design_path)
    print("==================================")
    print("Design matrix preview:")
    try:
        from IPython.display import display, HTML
        display(HTML(des.to_html(index=False)))
    except Exception:
        print(des.to_string(index=False))
    print("Design matrix saved at:")
    print("\033[94m"+design_path+"\x1b[0m")
    return des

def _resolve_design_matrix_path(path_value):
    path_value = os.path.abspath(os.path.expanduser(str(path_value).strip()))
    if path_value.endswith("design_matrix.txt"):
        return path_value
    return os.path.join(path_value, "design_matrix.txt")

def _prompt_design_matrix_for_new_rna_project(read_path_original, pairing):
    red = "\033[91m"
    blue = "\033[94m"
    reset = "\x1b[0m"
    print("==================================")
    print("How do you want to provide the design matrix?")
    print("Type "+blue+"1"+reset+" to provide an existing design_matrix.txt path")
    print("Type "+blue+"2"+reset+" to create it now from user inputs")
    design_mode = input().strip()

    if design_mode in ["1", "manual", "m"]:
        print("==================================")
        print("Copy the path to design_matrix.txt or its folder:")
        print(red+"If you want to use our example dataset, copy and paste this path below,"+reset)
        print(example_directory("rna", "manifest"))
        design_path = _resolve_design_matrix_path(input())
        if not os.path.exists(design_path):
            raise FileNotFoundError("design_matrix.txt was not found at: "+design_path)
        _display_design_matrix(design_path)
        return os.path.dirname(design_path)

    files = _fastq_files(read_path_original)
    print("==================================")
    print("FASTQ files detected:")
    print(pd.Series(files).to_string(index=False))
    rows = _paired_fastq_rows(files) if pairing == "y" else _single_fastq_rows(files)

    default_design_dir = os.path.join(res_dir, project_name, "data", "manifest")
    os.makedirs(default_design_dir, exist_ok=True)

    print("==================================")
    print("Enter design/metadata column names separated by commas.")
    print("For most RNA-seq projects, type "+blue+"treatment"+reset)
    metadata_input = input().strip()
    metadata_cols = [x.strip() for x in metadata_input.split(",") if len(x.strip()) > 0]
    if len(metadata_cols) == 0:
        metadata_cols = ["treatment"]
    metadata_cols = [re.sub(r"[^A-Za-z0-9_]+", "_", x).strip("_") or "condition" for x in metadata_cols]

    records = []
    used_samples = {}
    for sample_base, filename in rows:
        inferred_sample = _clean_sample_name(sample_base)
        print("==================================")
        print("Detected sample: "+blue+inferred_sample+reset)
        print("FASTQ: "+filename)
        print("Include this sample in design_matrix.txt? (y/n)")
        include_sample = _normalize_yes_no(input())
        if include_sample == "":
            include_sample = "y"
        if include_sample != "y":
            print("Skipping "+inferred_sample)
            continue
        print("Sample name:")
        print(red+"Press Enter to use inferred sample name: "+blue+inferred_sample+reset)
        sample_input = input().strip()
        sample = _unique_sample_name(sample_input if len(sample_input) > 0 else inferred_sample, used_samples)
        row = {"sample": sample}
        for col in metadata_cols:
            print("Enter "+col+" for "+sample+":")
            value = input().strip()
            row[col] = re.sub(r"\s+", "_", value) if len(value) > 0 else "NA"
        row["filename"] = filename
        records.append(row)

    if len(records) == 0:
        raise ValueError("No samples were included in design_matrix.txt.")

    des = pd.DataFrame(records, columns=["sample"]+metadata_cols+["filename"])
    design_path = os.path.join(default_design_dir, "design_matrix.txt")
    des.to_csv(design_path, sep="\t", index=False)
    _display_design_matrix(design_path)
    return default_design_dir


def filetransfer_Prep():
        
    global project_name
    global param
    global res_dir

    jump_results = _maybe_launch_results_explorer_from_setup()
    if jump_results is not None:
        read_path_original,read_path_destination,scriptpath_copy,genome,pairing,inpath_design = jump_results
        return _with_slash(read_path_original),_with_slash(read_path_destination),scriptpath_copy,genome,pairing,_with_slash(inpath_design)

    os.makedirs(res_dir+project_name+"/data/",exist_ok=True)
    #os.makedirs(res_dir+project_name+"/data/manifest/",exist_ok=True)
    os.makedirs(res_dir+project_name+"/log/",exist_ok=True)
    
    if os.path.exists(res_dir+project_name+"/log/output_listFastq.txt") & os.path.exists(res_dir+project_name+"/log/error_listFastq.txt"):
        os.remove(res_dir+project_name+"/log/output_listFastq.txt")
        os.remove(res_dir+project_name+"/log/error_listFastq.txt")
    if param == "n":
        read_path_destination = res_dir+project_name+"/data/fastq/"
        red = "\033[91m"
        blue = "\033[94m"
        reset = "\x1b[0m"

        print("==================================")
        print("Copy the path to your original read files folder:")
        print(red+"If you want to use our example dataset, copy and paste this path below,"+reset)
        print(example_directory("rna", "fastq"))
        read_path_original = os.path.abspath(os.path.expanduser(input().strip()))

        print("==================================")
        print("Are the reads paired-end or single-end?")
        print("Type "+blue+"paired"+reset+" for paired-end or "+blue+"single"+reset+" for single-end")
        pairing_answer = _normalize_yes_no(input())
        if pairing_answer not in ["y", "n"]:
            raise ValueError("Please answer paired/single or y/n for read pairing.")
        pairing = pairing_answer

        inpath_design = _prompt_design_matrix_for_new_rna_project(read_path_original, pairing)

        genome, genome_version = _prompt_genome_reference()

        print("==================================")
        print("Do you want to copy your fastq files to your home folder? Only recommended if the files are not in your lab/home folder yet or they will be removed in the near future:(y/n)")
        copyfastq = input().strip().lower()
        if copyfastq == 'n':
            read_path_destination = read_path_original
            os.makedirs(res_dir+project_name+"/data/fastq/",exist_ok=True)
        else:
            print("Read files will be copied to "+res_dir+project_name+"/data/fastq/")
        print("==================================")
        print("You'll be working with "+red+project_name+reset+" folder")
        print("Re-running any cell will overwrite existing outputs in folder "+red+project_name+reset)
        print("If you don't want to overwrite, please re-run this cell and specify a different unique project_name.")
    
        scriptpath_listdir = "../scripts_DoNotTouch/fastq/qsub_listdir.sh"
        scriptpath_copy = "../scripts_DoNotTouch/fastq/qsub_copy.sh"
    
        des=pd.read_table(inpath_design+"/design_matrix.txt")
        filename=des.iloc[:,len(des.columns)-1]
        detected_pairing = 'y' if filename.astype(str).str.contains('_R2_').any() else 'n'
        if detected_pairing != pairing:
            print(red+"WARNING: Your selected pairing does not match the design matrix filenames. Using your selected pairing: "+pairing+reset)

        _save_config_updates(project_name=project_name,
                             parameters_exist=param,
                             results_directory=res_dir,
                             read_path_original=read_path_original,
                             read_path_destination=read_path_destination,
                             genome=genome,
                             genome_version=genome_version,
                             pairing=pairing,
                             inpath_design=inpath_design,
                             scriptpath_listdir=scriptpath_listdir,
                             scriptpath_copy=scriptpath_copy,
                             visualizer_data_dir=res_dir+project_name+"/data")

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
        listori = listori[listori[0].str.lower().str.endswith(tuple(_FASTQ_SUFFIXES))]
        print(listori)

        dirfileset = read_path_original + listori[listori[0].str.lower().str.endswith(tuple(_FASTQ_SUFFIXES))]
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
    
    dirlist = dirlist[dirlist.str.lower().str.endswith(tuple(_FASTQ_SUFFIXES))]
    print(dirlist)
    
    dirfileset = directory + dirlist
    
    rmhidden = [shutil.rmtree(f) for f in os.listdir(res_dir+project_name+"/data/fastq") if f.startswith(".")]
    
    return dirfileset

def filetransfer_Convert(directory,inpath_design):
    
    des=pd.read_table(_design_matrix_path(inpath_design))
    filename=des.iloc[:,len(des.columns)-1].astype(str)

    dirlist = pd.Series(os.listdir(directory))    
    dirlist = dirlist[dirlist.str.lower().str.endswith(tuple(_FASTQ_SUFFIXES))]
    dirlist.index = range(len(dirlist))
    
    for i in range(len(dirlist)):
        for j in range(len(filename)):
            if dirlist[i] in filename[j]:
                newname=_clean_sample_name(des.iloc[j,0])+_fastq_read_suffix(dirlist[i])
                if dirlist[i] != newname:
                    os.rename(os.path.join(directory,dirlist[i]),os.path.join(directory,newname))
     
    print("Here's the list of name-converted read files:")
    print("Index")
    dirlist = pd.Series(os.listdir(directory))
    
    dirlist = dirlist[dirlist.str.lower().str.endswith(tuple(_FASTQ_SUFFIXES))]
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
        stderr, stdout = _sample_log_args("fastQC", _sample_from_path(file))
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
    
    files = _fastq_files(directory)
    rows = _paired_fastq_rows(files) if pairing == "y" else _single_fastq_rows(files)
    
    outdir_cutadapt = res_dir+project_name+"/data/cutadapt/"
    os.makedirs(outdir_cutadapt,exist_ok=True)
    
    print("Trimmed reads results will be stored in "+res_dir+project_name+"/data/cutadapt/")
    
    read1_names = []
    read2_names = []
    for sample_base, filename in rows:
        read1, read2 = _read_names_from_design_value(filename, pairing)
        read1_names.append(read1)
        read2_names.append(read2)
    
    read1_list = pd.Series([_read_path_from_name(directory, x) for x in read1_names])
    read2_list = pd.Series([_read_path_from_name(directory, x) for x in read2_names])
    trimmed1_list = pd.Series([os.path.join(outdir_cutadapt, os.path.basename(x)) for x in read1_names])
    trimmed2_list = pd.Series([os.path.join(outdir_cutadapt, os.path.basename(x)) for x in read2_names])
    
    if pairing == "y":
        scriptpath_cutadapt = '../scripts_DoNotTouch/cutadapt_PE/qsub_cutadapt_PE.sh'
    else:
        scriptpath_cutadapt = '../scripts_DoNotTouch/cutadapt_SE/qsub_cutadapt_SE.sh'
        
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
        stderr, stdout = _sample_log_args("cutadapt", _sample_from_path(read1_list[i]))
        command = "sbatch "+stderr+" "+stdout+" "+scriptpath_cutadapt+" "+minlen+" "+adapter+" "+adapter2+" "+trimmed1_list[i]+" "+trimmed2_list[i]+" "+read1_list[i]+" "+read2_list[i]+" "+project_name
        #command = "source "+scriptpath_cutadapt+" "+minlen+" "+adapter+" "+adapter2+" "+trimmed1_list[i]+" "+trimmed2_list[i]+" "+read1_list[i]+" "+read2_list[i]+" "+project_name 
        job = os.popen(command).read().splitlines()
        print(job[0])
        #print(job[1])

        jobid.append(job[0].split(' ')[3])
        #jobid.append(job[1].split(' ')[2])
    
    return jobid

def star_Prep(genome,pairing,read_dir,inpath_design):
        
    global project_name
    global res_dir

    if os.path.exists(res_dir+project_name+"/log/output_star.txt") & os.path.exists(res_dir+project_name+"/log/error_star.txt"):
        os.remove(res_dir+project_name+"/log/output_star.txt")
        os.remove(res_dir+project_name+"/log/error_star.txt")
    
    print("========================================")
    print("If you have trimmed the adapters with cutadapt prior, do you want to use these trimmed reads instead?:(y/n)")
    usetrim = input()
    if usetrim == 'y':
        read_dir = res_dir+project_name+"/data/cutadapt/"
    print("========================================")
    
    des = pd.read_table(_design_matrix_path(inpath_design))
    prefix = pd.Series(des.iloc[:,0].astype(str))
    
    out_dir = res_dir+project_name+"/data/star/"
   
    for i in range(len(prefix)):
        os.makedirs(out_dir+prefix[i],exist_ok=True)

    print("STAR alignment results will be stored in "+res_dir+project_name+"/data/star/")
    
    ref = _rnaseq_reference(genome)
    genome = ref["species"]
    genome_index_path = ref["star_index"]
    print("Using STAR reference: "+ref["label"])
    
    read1_list, read2_list = _design_fastq_lists(inpath_design, read_dir, pairing, use_trimmed=(usetrim == 'y'))
    out_prefix_list = out_dir+prefix+'/'+prefix
    
    if pairing == 'y':
        scriptpath_star = '../scripts_DoNotTouch/STAR/qsub_star_PE.sh'
    else:
        scriptpath_star = '../scripts_DoNotTouch/STAR/qsub_star_SE.sh'

    _save_config_updates(genome=genome, genome_version=ref["key"], pairing=pairing, inpath_design=inpath_design, read_path_destination=read_dir, out_dir_star=out_dir)
    return genome_index_path,read1_list,read2_list,out_prefix_list,out_dir,scriptpath_star

def star_PrepDirect():
    
    genome, genome_version = _saved_or_prompt_genome_reference()
    pairing = _saved_or_prompt("pairing", "Are the reads paired-end:(e.g y/n)")
    read_path_destination = _saved_or_prompt("read_path_destination",
                                             "Specify the path to fastq folder used for alignment:",
                                             default=res_dir+project_name+"/data/fastq/")
    _save_config_updates(genome=genome, genome_version=genome_version, pairing=pairing, read_path_destination=read_path_destination)
    return genome,pairing,_with_slash(read_path_destination)

def star_RunAlignment(genome_index_path,read1_list,read2_list,out_prefix_list,out_dir,scriptpath_star):
        
    global project_name
    global res_dir
    
    jobid = []
    for i in range(len(out_prefix_list)):
        stderr, stdout = _sample_log_args("star", _sample_from_path(out_prefix_list[i]))
        command = "sbatch "+stderr+" "+stdout+" "+scriptpath_star+" "+out_prefix_list[i]+" "+genome_index_path+" "+read1_list[i]+" "+read2_list[i]+" "+project_name
        #command = "source "+scriptpath_star+" "+out_prefix_list[i]+" "+genome_index_path+" "+read1_list[i]+" "+read2_list[i]+" "+project_name
        job = os.popen(command).read().splitlines()
        print(job[0])
        #print(job[1])
        jobid.append(job[0].split(' ')[3])
        #jobid.append(job[1].split(' ')[2])
    
    return jobid

def star_ListDir(directory):
    
    global project_name
    global res_dir
    
    starlogdir = res_dir+project_name+"/data/star_summary/"
    os.makedirs(starlogdir,exist_ok=True)
    
    dirlist = pd.Series(os.listdir(directory))
    log_parts = []

    for file in dirlist:
        logfile = os.path.join(directory,file,file+"Log.final.out")
        if not os.path.exists(logfile):
            print("WARNING: STAR Log.final.out not found yet: "+logfile)
            continue

        log_df = pd.read_table(logfile,comment='#',header=None,sep="\t",index_col=[0])
        log_df.index = log_df.index.astype(str).str.replace(r'\|$', '', regex=True).str.strip()
        log_raw = log_df.rename({log_df.columns[0]:file},axis='columns')
        log_parts.append(log_raw)

    if len(log_parts) == 0:
        raise FileNotFoundError("No STAR Log.final.out files were found.")

    log_matrix = pd.concat(log_parts,axis=1)

    log_matrix.to_csv(starlogdir+'summary_matrix.txt',sep='\t')        
    
    return log_matrix

def kallisto_Prep(genome,pairing,read_dir,inpath_design):
        
    global project_name
    global res_dir

    if os.path.exists(res_dir+project_name+"/log/output_kallisto.txt") & os.path.exists(res_dir+project_name+"/log/error_kallisto.txt"):
        os.remove(res_dir+project_name+"/log/output_kallisto.txt")
        os.remove(res_dir+project_name+"/log/error_kallisto.txt")
    
    print("========================================")
    print("If you have trimmed the adapters with cutadapt prior, do you want to use these trimmed reads instead?:(y/n)")
    usetrim = input()
    if usetrim == 'y':
        read_dir = res_dir+project_name+"/data/cutadapt/"
    print("========================================")

    des = pd.read_table(_design_matrix_path(inpath_design))
    prefix = pd.Series(des.iloc[:,0].astype(str))
    
    out_dir_kal = res_dir+project_name+"/data/kallisto/"
   
    for i in range(len(prefix)):
        os.makedirs(out_dir_kal+prefix[i],exist_ok=True)

    print("Kallisto pseudo-alignment results will be stored in "+res_dir+project_name+"/data/kallisto/")
    
    ref = _rnaseq_reference(genome)
    genome = ref["species"]
    genome_index_path = ref["kallisto_index"]
    print("Using kallisto reference: "+ref["label"])
    
    read1_list, read2_list = _design_fastq_lists(inpath_design, read_dir, pairing, use_trimmed=(usetrim == 'y'))
    out_prefix_list = out_dir_kal+prefix+'/'
    
    if pairing == 'y':
        scriptpath_kallisto = '../scripts_DoNotTouch/Kallisto/qsub_kallisto_PE.sh'
    else:
        scriptpath_kallisto = '../scripts_DoNotTouch/Kallisto/qsub_kallisto_SE.sh'

    _save_config_updates(genome=genome, genome_version=ref["key"], pairing=pairing, inpath_design=inpath_design, read_path_destination=read_dir, out_dir_kallisto=out_dir_kal, feature='gene_id')
    return genome_index_path,read1_list,read2_list,out_prefix_list,out_dir_kal,scriptpath_kallisto

def kallisto_PrepDirect():
    
    genome, genome_version = _saved_or_prompt_genome_reference()
    pairing = _saved_or_prompt("pairing", "Are the reads paired-end:(e.g y/n)")
    read_path_destination = _saved_or_prompt("read_path_destination",
                                             "Specify the path to fastq folder used for alignment:",
                                             default=res_dir+project_name+"/data/fastq/")
    _save_config_updates(genome=genome, genome_version=genome_version, pairing=pairing, read_path_destination=read_path_destination)
    return genome,pairing,_with_slash(read_path_destination)

def kallisto_RunAlignment(genome_index_path,read1_list,read2_list,out_prefix_list,out_dir_kal,scriptpath_kallisto):
        
    global project_name
    global res_dir
    
    jobid = []
    for i in range(len(out_prefix_list)):
        stderr, stdout = _sample_log_args("kallisto", _sample_from_path(out_prefix_list[i]))
        command = "sbatch "+stderr+" "+stdout+" "+scriptpath_kallisto+" "+out_prefix_list[i]+" "+genome_index_path+" "+read1_list[i]+" "+read2_list[i]+" "+project_name
        #command = "source "+scriptpath_kallisto+" "+out_prefix_list[i]+" "+genome_index_path+" "+read1_list[i]+" "+read2_list[i]+" "+project_name
        job = os.popen(command).read().splitlines()
        print(job[0])
        #print(job[1])
        jobid.append(job[0].split(' ')[3])
        #jobid.append(job[1].split(' ')[2])
    
    return jobid

def featurecounts_ListDir(prefix,count_prefix_list):
    
    global project_name
    global res_dir
    
    outpath_counts = res_dir+project_name+"/data/counts/"
    os.makedirs(outpath_counts,exist_ok=True)
    print("Featurecounts summary matrix is stored in "+res_dir+project_name+"/data/counts/")
    
    log_parts = []
    for i, file in enumerate(count_prefix_list):
        logfile = file+"_counts.txt.summary"
        if not os.path.exists(logfile):
            print("WARNING: featureCounts summary file not found yet: "+logfile)
            continue
        log_df = pd.read_table(logfile,comment='#',header=0,sep="\t",index_col=[0])
        sample_name = str(prefix[i])
        log_raw = log_df.iloc[:,[0]].rename({log_df.columns[0]:sample_name},axis='columns')
        log_parts.append(log_raw)

    if len(log_parts) == 0:
        raise FileNotFoundError("No featureCounts *.summary files were found.")

    log_matrix = pd.concat(log_parts,axis=1)

    log_matrix.to_csv(outpath_counts+'featurecounts_summary.txt',sep='\t')        
    
    return log_matrix

def _prompt_featurecounts_feature():
    valid = ["gene_id", "gene_name"]
    feature_default = str(_config_value("featurecounts_feature", "")).strip()
    if feature_default not in valid:
        legacy_default = str(_config_value("feature", "")).strip()
        feature_default = legacy_default if legacy_default in valid else "gene_name"

    while True:
        print("========================================")
        print("Specify the genomic feature to quantify with featureCounts (gene_id or gene_name):")
        print("Press enter/return to use "+str(feature_default))
        feature = input().strip()
        if len(feature) == 0:
            feature = feature_default
        feature = feature.lower()
        if feature in valid:
            return feature
        print("Please type gene_id or gene_name.")

def featurecounts_Prep(genome,out_dir,pairing):
    
    global project_name
    global res_dir
    
    if os.path.exists(res_dir+project_name+"/log/output_featurecounts.txt") & os.path.exists(res_dir+project_name+"/log/error_featurecounts.txt"):
        os.remove(res_dir+project_name+"/log/output_featurecounts.txt")
        os.remove(res_dir+project_name+"/log/error_featurecounts.txt")
    
    prefix = pd.Series(os.listdir(out_dir))
    
    count_dir = res_dir+project_name+"/data/featurecounts/"
   
    for i in range(len(prefix)):
        os.makedirs(count_dir+prefix[i],exist_ok=True)
    
    ref = _rnaseq_reference(genome)
    genome = ref["species"]
    GTF = ref["gtf"]
    strandBED = ref["strand_bed"]
    print("Using featureCounts reference: "+ref["label"])
    
    if pairing == "y":
        scriptpath_featurecounts = '../scripts_DoNotTouch/featureCounts/qsub_featurecounts_PE.sh'
    else:
        scriptpath_featurecounts = '../scripts_DoNotTouch/featureCounts/qsub_featurecounts_SE.sh'

    feature = _prompt_featurecounts_feature()
    
    count_prefix_list = count_dir+prefix+'/'+prefix
    bam_list = out_dir+prefix+'/'+prefix+'Aligned.sortedByCoord.out.bam'

    _save_config_updates(genome=genome,
                         genome_version=ref["key"],
                         pairing=pairing,
                         out_dir_star=out_dir,
                         out_dir_featurecounts=count_dir,
                         featurecounts_feature=feature)
    return scriptpath_featurecounts,GTF,bam_list,count_prefix_list,prefix,feature,strandBED

def featurecounts_PrepDirect():
    
    genome, genome_version = _saved_or_prompt_genome_reference()
    pairing = _saved_or_prompt("pairing", "Are the reads paired-end:(e.g y/n)")
    out_dir = _saved_or_prompt("out_dir_star",
                               "Specify the path to alignment folder used for quantification:",
                               default=res_dir+project_name+"/data/star/")
    _save_config_updates(genome=genome, genome_version=genome_version, pairing=pairing, out_dir_star=out_dir)
    return genome,pairing,_with_slash(out_dir)

def featurecounts_RunQuantification(scriptpath_featurecounts,GTF,bam_list,count_prefix_list,feature,strandBED):
     
    global project_name
    global res_dir
    
    jobid = []
    for i in range(len(bam_list)):
        stderr, stdout = _sample_log_args("featurecounts", _sample_from_path(bam_list[i]))
        command = "sbatch "+stderr+" "+stdout+" "+scriptpath_featurecounts+" "+bam_list[i]+" "+GTF+" "+feature+" "+count_prefix_list[i]+" "+strandBED+" "+project_name
        #command = "source "+scriptpath_featurecounts+" "+bam_list[i]+" "+GTF+" "+feature+" "+count_prefix_list[i]+" "+strandBED+" "+project_name
        job = os.popen(command).read().splitlines()
        print(job[0])
        #print(job[1])
        jobid.append(job[0].split(' ')[3])
        #jobid.append(job[1].split(' ')[2])
    
    return jobid

def featurecounts_CreateCountMatrix():

    global project_name
    global res_dir
    
    inpath_counts = res_dir+project_name+"/data/featurecounts/"
    outpath_counts = res_dir+project_name+"/data/counts/"
    print("Count matrix is stored in "+res_dir+project_name+"/data/counts/")

    filelist=sorted([f for f in os.listdir(inpath_counts) if not f.startswith('.')])

    i = 0

    for file in filelist:
        i += 1
        count_df = pd.read_table(os.path.join(inpath_counts,file,file+'_counts.txt'),comment='#',header=[0],index_col=[0])
        count_raw = count_df.drop(['Chr','Start','End','Strand','Length'],axis=1)
        count_raw = count_raw.rename({count_raw.columns[0]:file},axis='columns')
        if i == 1 :
            count_matrix = count_raw
        else :
            count_matrix = pd.concat([count_matrix,count_raw],axis=1)

    count_matrix.columns=count_matrix.columns.str.replace(r'_counts\.txt$', '', regex=True)
    count_matrix.to_csv(outpath_counts+'count_matrix.txt',sep='\t')

    _save_config_updates(outpath_counts=outpath_counts)
    return outpath_counts,count_matrix

def rsem_Prep(genome,out_dir,pairing):
    
    global project_name
    global res_dir
    
    if os.path.exists(res_dir+project_name+"/log/output_rsem.txt") & os.path.exists(res_dir+project_name+"/log/error_rsem.txt"):
        os.remove(res_dir+project_name+"/log/output_rsem.txt")
        os.remove(res_dir+project_name+"/log/error_rsem.txt")
    
    prefix = pd.Series(os.listdir(out_dir))
    
    count_dir = res_dir+project_name+"/data/rsem/"
   
    for i in range(len(prefix)):
        os.makedirs(count_dir+prefix[i],exist_ok=True)
    
    ref = _rnaseq_reference(genome)
    genome = ref["species"]
    rsem_index = ref["rsem_index"]
    strandBED = ref["strand_bed"]
    print("Using RSEM reference: "+ref["label"])
    
    if pairing == "y":
        scriptpath_rsem = '../scripts_DoNotTouch/RSEM/qsub_RSEM_PE.sh'
    else:
        scriptpath_rsem = '../scripts_DoNotTouch/RSEM/qsub_RSEM_SE.sh'

    feature = "gene_id"
    
    count_prefix_list = count_dir+prefix+'/'+prefix
    bam_list = out_dir+prefix+'/'+prefix+'Aligned.sortedByCoord.out.bam'
    bamTranscript_list = out_dir+prefix+'/'+prefix+'Aligned.toTranscriptome.out.bam'

    _save_config_updates(genome=genome, genome_version=ref["key"], pairing=pairing, out_dir_star=out_dir, out_dir_rsem=count_dir, feature=feature)
    return scriptpath_rsem,rsem_index,bam_list,count_prefix_list,prefix,feature,strandBED,bamTranscript_list

def rsem_PrepDirect():
    
    genome, genome_version = _saved_or_prompt_genome_reference()
    pairing = _saved_or_prompt("pairing", "Are the reads paired-end:(e.g y/n)")
    out_dir = _saved_or_prompt("out_dir_star",
                               "Specify the path to alignment folder used for quantification:",
                               default=res_dir+project_name+"/data/star/")
    _save_config_updates(genome=genome, genome_version=genome_version, pairing=pairing, out_dir_star=out_dir)
    return genome,pairing,_with_slash(out_dir)

def rsem_RunQuantification(scriptpath_rsem,rsem_index,bam_list,count_prefix_list,feature,strandBED,bamTranscript_list):
     
    global project_name
    global res_dir
    
    jobid = []
    for i in range(len(bam_list)):
        stderr, stdout = _sample_log_args("rsem", _sample_from_path(bam_list[i]))
        command = "sbatch "+stderr+" "+stdout+" "+scriptpath_rsem+" "+bam_list[i]+" "+rsem_index+" "+feature+" "+count_prefix_list[i]+" "+strandBED+" "+bamTranscript_list[i]+" "+project_name
        #command = "source "+scriptpath_rsem+" "+bam_list[i]+" "+rsem_index+" "+feature+" "+count_prefix_list[i]+" "+strandBED+" "+bamTranscript_list[i]+" "+project_name
        job = os.popen(command).read().splitlines()
        print(job[0])
        #print(job[1])
        jobid.append(job[0].split(' ')[3])
        #jobid.append(job[1].split(' ')[2])
    
    return jobid
    
def rsem_CreateCountMatrix():

    global project_name
    global res_dir
    
    inpath_counts = res_dir+project_name+"/data/rsem/"
    outpath_counts = res_dir+project_name+"/data/counts/"
    print("Count matrix is stored in "+res_dir+project_name+"/data/counts/")

    filelist=sorted([f for f in os.listdir(inpath_counts) if not f.startswith('.')])

    i = 0

    for file in filelist:
        i += 1
        gene_df = pd.read_table(os.path.join(inpath_counts,file,file+'.genes.results'),comment='#',header=[0],index_col=[0])
        isoform_df = pd.read_table(os.path.join(inpath_counts,file,file+'.isoforms.results'),comment='#',header=[0],index_col=[0])
        
        gene_tpm_raw = gene_df.drop(['transcript_id(s)','length','effective_length','expected_count','FPKM'],axis=1)
        gene_fpkm_raw = gene_df.drop(['transcript_id(s)','length','effective_length','expected_count','TPM'],axis=1)
        
        isoform_tpm_raw = isoform_df.drop(['length','effective_length','expected_count','IsoPct','FPKM'],axis=1)
        isoform_fpkm_raw = isoform_df.drop(['length','effective_length','expected_count','IsoPct','TPM'],axis=1)
        
        gene_tpm_raw = gene_tpm_raw.rename({gene_tpm_raw.columns[0]:file},axis='columns')
        gene_fpkm_raw = gene_fpkm_raw.rename({gene_fpkm_raw.columns[0]:file},axis='columns')
        isoform_tpm_raw = isoform_tpm_raw.rename({isoform_tpm_raw.columns[1]:file},axis='columns')
        isoform_fpkm_raw = isoform_fpkm_raw.rename({isoform_fpkm_raw.columns[1]:file},axis='columns')
        
        if i == 1 :
            gene_tpm_matrix = gene_tpm_raw
            gene_fpkm_matrix = gene_fpkm_raw
            isoform_tpm_matrix = isoform_tpm_raw
            isoform_fpkm_matrix = isoform_fpkm_raw
        else :
            gene_tpm_matrix = pd.concat([gene_tpm_matrix,gene_tpm_raw],axis=1)
            gene_fpkm_matrix = pd.concat([gene_fpkm_matrix,gene_fpkm_raw],axis=1)
            
            isoform_tpm_raw = isoform_tpm_raw.drop(['gene_id'],axis=1)
            isoform_fpkm_raw = isoform_fpkm_raw.drop(['gene_id'],axis=1)
            
            isoform_tpm_matrix = pd.concat([isoform_tpm_matrix,isoform_tpm_raw],axis=1)
            isoform_fpkm_matrix = pd.concat([isoform_fpkm_matrix,isoform_fpkm_raw],axis=1)

    gene_tpm_matrix.to_csv(outpath_counts+'gene_tpm_matrix.txt',sep='\t')
    gene_fpkm_matrix.to_csv(outpath_counts+'gene_fpkm_matrix.txt',sep='\t')
    
    isoform_tpm_matrix.to_csv(outpath_counts+'isoform_tpm_matrix.txt',sep='\t')
    isoform_fpkm_matrix.to_csv(outpath_counts+'isoform_fpkm_matrix.txt',sep='\t')

    _save_config_updates(outpath_counts=outpath_counts, feature='gene_id')
    return outpath_counts,gene_tpm_matrix,gene_fpkm_matrix,isoform_tpm_matrix,isoform_fpkm_matrix

def deseq2_Prep(inpath_design):
    
    global project_name
    global res_dir
    
    outpath = res_dir+project_name+"/data/deseq2/"
    os.makedirs(outpath,exist_ok=True)
    print("DESeq2 results are stored in "+res_dir+project_name+"/data/deseq2/")

    design = pd.read_table(inpath_design+'/design_matrix.txt',index_col=0)
    design = design.iloc[:,:len(design.columns)-1]

    print("========================================")
    print("If you have a redundant variable/column in your design matrix,")
    print("please type the name of that variable/column(e.g age)")
    print("Otherwise, leave it blank and press enter/return")
    redundant=input()
    if len(redundant) == 0:
        redundant = "NoRedundant"
    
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
    
    scriptpath_deseq2 = '../scripts_DoNotTouch/DESeq2/qsub_deseq2.sh'
    Rpath_deseq2 = '../scripts_DoNotTouch/DESeq2/DESeq2.R'
    
    _save_config_updates(inpath_design=inpath_design,
                         outpath_deseq2=outpath,
                         refcond=refcond,
                         compared=compared,
                         redundant=redundant)
    return scriptpath_deseq2,Rpath_deseq2,outpath,refcond,compared,design_var,redundant
    
def deseq2_PrepDirect():
    
    outpath_counts = _saved_or_prompt("outpath_counts",
                                      "Specify the path to folder containing count_matrix.txt used for DE:",
                                      default=res_dir+project_name+"/data/counts/")
    inpath_design = _saved_or_prompt("inpath_design",
                                     "Specify the path to folder containing design_matrix.txt used for DE:",
                                     example=example_directory("rna", "manifest"))
    _save_config_updates(outpath_counts=outpath_counts, inpath_design=inpath_design)
    return _with_slash(outpath_counts),_with_slash(inpath_design)

def deseq2_RunDE(scriptpath_deseq2,Rpath_deseq2,inpath_counts,inpath_design,outpath,refcond,compared,redundant):
    
    global project_name
    global res_dir
    
    jobid = []
    stderr, stdout = _sample_log_args("deseq2", str(compared)+"_vs_"+str(refcond))
    command = "sbatch "+stderr+" "+stdout+" "+scriptpath_deseq2+" "+Rpath_deseq2+" "+inpath_counts+"/count_matrix.txt"+" "+inpath_design+"/design_matrix.txt"+" "+outpath+" "+refcond+" "+compared+" "+redundant+" "+project_name
    #command = "source "+scriptpath_deseq2+" "+Rpath_deseq2+" "+inpath_counts+"/count_matrix.txt"+" "+inpath_design+"/design_matrix.txt"+" "+outpath+" "+refcond+" "+compared+" "+redundant+" "+project_name
    job = os.popen(command).read().splitlines()
    print(job[0])
    #print(job[1])
    jobid.append(job[0].split(' ')[3])
    #jobid.append(job[1].split(' ')[2])

    return jobid

def shiny_Prep(data_dir=None, inpath_design=None):
    
    global project_name
    global res_dir

    cfg = _load_config_module()
    project_name = getattr(cfg, "project_name", project_name)
    res_dir = getattr(cfg, "results_directory", res_dir)

    shiny_dir = "../scripts_DoNotTouch/Shiny/"
    shiny_dir_abs = os.path.abspath(os.path.expanduser(shiny_dir))
    outpath_shiny = res_dir+project_name+"/shiny/"
    os.makedirs(outpath_shiny,exist_ok=True)

    default_data_dir = os.path.abspath(os.path.expanduser(res_dir+project_name+"/data"))
    if data_dir is None or len(str(data_dir).strip()) == 0:
        data_dir = default_data_dir
    else:
        data_dir = os.path.abspath(os.path.expanduser(data_dir))

    design_base = inpath_design if inpath_design is not None else getattr(cfg, "inpath_design", "")
    if len(design_base) > 0:
        design_base = os.path.abspath(os.path.expanduser(design_base))
        if design_base.endswith("design_matrix.txt"):
            design_matrix_path = design_base
        else:
            design_matrix_path = os.path.join(design_base, "design_matrix.txt")
    else:
        design_matrix_path = ""

    if (len(design_matrix_path) == 0) or (not os.path.exists(design_matrix_path)):
        print("========================================")
        print("Paste the full path to design_matrix.txt used for this project:")
        print("If you paste the folder instead, design_matrix.txt will be added automatically.")
        user_design = os.path.expanduser(input()).strip()
        if user_design.endswith("design_matrix.txt"):
            candidate = user_design
        else:
            candidate = os.path.join(user_design, "design_matrix.txt")
        design_matrix_path = os.path.abspath(candidate)
    else:
        design_matrix_path = os.path.abspath(design_matrix_path)

    config_path = outpath_shiny+"shiny_results_config.R"
    with open(config_path, "w") as config_file:
        config_file.write('project_name <- "'+project_name+'"'+'\n')
        config_file.write('results_root <- "'+os.path.abspath(os.path.expanduser(res_dir))+'"'+'\n')
        config_file.write('data_dir <- "'+data_dir+'"'+'\n')
        config_file.write('design_matrix_path <- "'+design_matrix_path+'"'+'\n')
        config_file.write('host <- "0.0.0.0"'+'\n')
        config_file.write('port <- 3838'+'\n')
        config_file.write('logo_search_dirs <- c('+'\n')
        config_file.write('  "'+os.path.abspath(os.path.expanduser("../scripts_DoNotTouch"))+'"'+'\n')
        config_file.write(')'+'\n')

    _save_config_updates(visualizer_data_dir=data_dir, inpath_design=os.path.dirname(design_matrix_path))

    config_path_abs = os.path.abspath(config_path)

    return shiny_dir_abs, outpath_shiny, config_path_abs


def _port_is_available(port, bind_host="127.0.0.1"):

    sock = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    try:
        sock.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        sock.bind((bind_host, int(port)))
    except OSError:
        return False
    finally:
        sock.close()
    return True


def _pick_available_port(start_port=3838, end_port=3900):

    for port in range(int(start_port), int(end_port) + 1):
        if _port_is_available(port):
            return port
    raise RuntimeError("No free Shiny port found between {} and {}".format(start_port, end_port))


def shiny_Launch(shiny_dir, shiny_config_path, port=None, proxy_mode="relative", port_min=3838, port_max=3900, host="0.0.0.0"):

    if port is None:
        port = _pick_available_port(start_port=port_min, end_port=port_max)

    port = int(port)
    launch_cmd = [
        "bash",
        os.path.join(shiny_dir, "run_rnaseq_results_explorer.sh"),
        shiny_config_path,
        host,
        str(port)
    ]

    proc = subprocess.Popen(
        launch_cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True
    )

    prefix = os.environ.get("JUPYTERHUB_SERVICE_PREFIX", "/").rstrip("/")
    proxy_relative_suffix = "/proxy/{}/".format(port)
    proxy_absolute_suffix = "/proxy/absolute/{}/".format(port)
    proxy_relative_path = prefix + proxy_relative_suffix if prefix else proxy_relative_suffix
    proxy_absolute_path = prefix + proxy_absolute_suffix if prefix else proxy_absolute_suffix
    proxy_path = proxy_absolute_path if proxy_mode == "absolute" else proxy_relative_path

    return {
        "proc": proc,
        "port": port,
        "proxy_path": proxy_path,
        "proxy_path_relative": proxy_relative_path,
        "proxy_path_absolute": proxy_absolute_path,
        "launch_cmd": launch_cmd
    }


def shiny_LaunchPy(shiny_dir, shiny_config_path, port=None, proxy_mode="relative", port_min=3838, port_max=3900, host="0.0.0.0", python_bin=None):

    if port is None:
        port = _pick_available_port(start_port=port_min, end_port=port_max)

    if python_bin is None or len(str(python_bin).strip()) == 0:
        python_bin = os.environ.get("PYTHON_BIN", "")
    if python_bin is None or len(str(python_bin).strip()) == 0:
        python_bin = "python"

    port = int(port)
    launch_cmd = [
        "bash",
        os.path.join(shiny_dir, "run_rnaseq_results_explorer_py.sh"),
        shiny_config_path,
        host,
        str(port),
        str(python_bin)
    ]

    proc = subprocess.Popen(
        launch_cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True
    )

    prefix = os.environ.get("JUPYTERHUB_SERVICE_PREFIX", "/").rstrip("/")
    proxy_relative_suffix = "/proxy/{}/".format(port)
    proxy_absolute_suffix = "/proxy/absolute/{}/".format(port)
    proxy_relative_path = prefix + proxy_relative_suffix if prefix else proxy_relative_suffix
    proxy_absolute_path = prefix + proxy_absolute_suffix if prefix else proxy_absolute_suffix
    proxy_path = proxy_absolute_path if proxy_mode == "absolute" else proxy_relative_path

    return {
        "proc": proc,
        "port": port,
        "proxy_path": proxy_path,
        "proxy_path_relative": proxy_relative_path,
        "proxy_path_absolute": proxy_absolute_path,
        "launch_cmd": launch_cmd,
        "python_bin": python_bin
    }



def _shiny_cleanup_shell_command(port=None, port_min=None, port_max=None):
    cleanup = (
        'for pf in ~/.rnaseq_shiny_*.pid; do '
        '[ -e "$pf" ] || continue; '
        'oldpid=$(cat "$pf" 2>/dev/null); '
        'if [ -n "$oldpid" ]; then kill "$oldpid" 2>/dev/null || true; fi; '
        'rm -f "$pf"; '
        'done'
    )
    if port is not None:
        ports = [int(port)]
    elif port_min is not None and port_max is not None:
        ports = list(range(int(port_min), int(port_max) + 1))
    else:
        ports = []
    if len(ports) > 0:
        if len(ports) == 1:
            port_loop = str(ports[0])
        else:
            port_loop = "$(seq "+str(ports[0])+" "+str(ports[-1])+")"
        cleanup += (
            '; if command -v lsof >/dev/null 2>&1; then '
            'for p in '+port_loop+'; do '
            'PIDS=$(lsof -ti :$p 2>/dev/null); '
            'if [ -n "$PIDS" ]; then kill $PIDS 2>/dev/null || true; fi; '
            'done; '
            'fi'
        )
    return cleanup


def _cleanup_local_shiny_processes(port=None, port_min=None, port_max=None):
    killed = []
    for pidfile_path in glob.glob(os.path.expanduser("~/.rnaseq_shiny_*.pid")):
        try:
            with open(pidfile_path) as f:
                pid = int(f.read().strip())
            try:
                os.kill(pid, signal.SIGTERM)
                killed.append("pid:"+str(pid))
            except OSError:
                pass
            os.remove(pidfile_path)
        except (OSError, ValueError):
            try:
                os.remove(pidfile_path)
            except OSError:
                pass
    if port is not None:
        ports = [int(port)]
    elif port_min is not None and port_max is not None:
        ports = list(range(int(port_min), int(port_max) + 1))
    else:
        ports = []
    for p in ports:
        try:
            pids = subprocess.check_output(
                ["lsof", "-ti", ":"+str(int(p))],
                stderr=subprocess.DEVNULL,
                universal_newlines=True
            ).split()
        except (OSError, subprocess.CalledProcessError):
            pids = []
        for pid_text in pids:
            try:
                os.kill(int(pid_text), signal.SIGTERM)
                killed.append("port:"+str(p)+"/pid:"+pid_text)
            except (OSError, ValueError):
                pass
    return sorted(set(killed))


def shiny_TerminalCommands(shiny_dir, shiny_config_path, username=None, server_host="bamdev1", port=None, port_min=3838, port_max=3900, server_only=False, minimal=False):

    if (not server_only) and (username is None or len(str(username).strip()) == 0):
        print("========================================")
        print("Enter your CSHL username (for SSH tunnel command):")
        username = input().strip()

    if port is None:
        port = _pick_available_port(start_port=port_min, end_port=port_max)
    port = int(port)

    run_script = os.path.join(shiny_dir, "run_rnaseq_results_explorer.sh")
    pidfile = "~/.rnaseq_shiny_{}.pid".format(port)
    logfile = "~/.rnaseq_shiny_{}.log".format(port)

    server_cmd = (
        "PORT={port}\n"
        "PIDFILE={pidfile}\n"
        "LOGFILE={logfile}\n"
        "{cleanup}\n"
        "nohup bash {script} {cfg} 0.0.0.0 $PORT > $LOGFILE 2>&1 &\n"
        "echo $! > $PIDFILE\n"
        "echo \"Started R Shiny PID $(cat $PIDFILE) on port $PORT\"\n"
        "echo \"Log: $LOGFILE\""
    ).format(
        port=port,
        pidfile=pidfile,
        logfile=logfile,
        cleanup=_shiny_cleanup_shell_command(port_min=port_min, port_max=port_max),
        script=run_script,
        cfg=shiny_config_path
    )

    local_cmd = None
    if not server_only:
        local_cmd = "ssh -N -L {p}:localhost:{p} {u}@{h}".format(
            p=port,
            u=username,
            h=server_host
        )

    stop_cmd = _shiny_cleanup_shell_command(port=port)

    if minimal:
        print(server_cmd)
        print(stop_cmd)
    else:
        print("========================================")
        print("Run this on bamdev1 terminal:")
        print(server_cmd)
        if not server_only:
            print("========================================")
            print("Run this on your local Mac terminal:")
            print(local_cmd)
            print("========================================")
            print("Open this in browser:")
            print("http://localhost:{}/".format(port))
        print("========================================")
        print("When done, stop the server on bamdev1 with:")
        print(stop_cmd)

    return {
        "port": port,
        "server_command": server_cmd,
        "local_tunnel_command": local_cmd,
        "browser_url": "http://localhost:{}/".format(port),
        "stop_command": stop_cmd,
        "pidfile": pidfile,
        "logfile": logfile
    }


def shiny_OutsideOneLiner(shiny_dir, shiny_config_path, username=None, server_host="bamdev1", port=None, port_min=3838, port_max=3900, print_stop=True, start_server_here=True):

    if username is None or len(str(username).strip()) == 0:
        username = os.environ.get("USER", "").strip()
    if username is None or len(str(username).strip()) == 0:
        print("Enter your CSHL username:")
        username = input().strip()

    if start_server_here:
        killed = _cleanup_local_shiny_processes(port_min=port_min, port_max=port_max)
        if len(killed) > 0:
            print("Stopped previous RNA-seq Shiny sessions before starting a new viewer: "+", ".join(killed))
            time.sleep(0.5)
        else:
            print("Checked RNA-seq Shiny ports "+str(port_min)+"-"+str(port_max)+"; no previous sessions found.")

    if port is None:
        port = _pick_available_port(start_port=port_min, end_port=port_max)
    port = int(port)

    run_script = os.path.join(shiny_dir, "run_rnaseq_results_explorer.sh")
    pidfile = "~/.rnaseq_shiny_{}.pid".format(port)
    logfile = "~/.rnaseq_shiny_{}.log".format(port)
    pidfile_expanded = os.path.expanduser(pidfile)
    logfile_expanded = os.path.expanduser(logfile)

    if start_server_here:
        _cleanup_local_shiny_processes(port)
        log_handle = open(logfile_expanded, "a")
        proc = subprocess.Popen(
            ["bash", run_script, shiny_config_path, "0.0.0.0", str(port)],
            stdin=subprocess.DEVNULL,
            stdout=log_handle,
            stderr=log_handle,
            start_new_session=True
        )
        log_handle.close()
        with open(pidfile_expanded, "w") as f:
            f.write(str(proc.pid))
        one_liner = "ssh -N -L {p}:localhost:{p} {u}@{h}".format(
            p=port,
            u=username,
            h=server_host
        )
    else:
        remote_start_cmd = (
            "{cleanup}; "
            "nohup bash {script} {cfg} 0.0.0.0 {port} > {log} 2>&1 < /dev/null & "
            "echo $! > {pid}"
        ).format(
            cleanup=_shiny_cleanup_shell_command(port_min=port_min, port_max=port_max),
            script=shlex.quote(run_script),
            cfg=shlex.quote(shiny_config_path),
            port=port,
            log=logfile,
            pid=pidfile
        )
        one_liner = (
            "PORT={port}; "
            "ssh {user}@{host} {remote}; "
            "ssh -N -L ${{PORT}}:localhost:${{PORT}} {user}@{host}"
        ).format(
            port=port,
            user=username,
            host=server_host,
            remote=shlex.quote(remote_start_cmd)
        )

    if start_server_here:
        stop_cmd = _shiny_cleanup_shell_command(port=port)
    else:
        stop_cmd = (
            "ssh {user}@{host} {remote}"
        ).format(
            user=username,
            host=server_host,
            remote=shlex.quote(_shiny_cleanup_shell_command(port=port))
        )

    red = "\033[91m"
    blue = "\033[94m"
    reset = "\x1b[0m"
    browser_url = "http://localhost:{}/".format(port)

    print("==================================")
    print(red+"In your local terminal, run this SSH tunnel command:"+reset)
    print(blue+one_liner+reset)
    print("==================================")
    print(red+"Then open this in your browser:"+reset)
    print(blue+browser_url+reset)
    if print_stop:
        print("==================================")
        print(red+"To close the viewer, press Ctrl+C in the terminal running the SSH tunnel. Old RNA-seq Shiny sessions are cleaned automatically the next time you launch the viewer."+reset)

    return {
        "port": port,
        "one_liner": one_liner,
        "stop_command": stop_cmd,
        "browser_url": "http://localhost:{}/".format(port)
    }


def shiny_ServerFirstCommands(shiny_dir, shiny_config_path, username=None, server_host="bamdev1", port=None, port_min=3838, port_max=3900, print_stop=True, after_login_only=True, minimal_after_login=True):

    if (not after_login_only) and (username is None or len(str(username).strip()) == 0):
        print("Enter your CSHL username:")
        username = input().strip()

    if port is None:
        port = _pick_available_port(start_port=port_min, end_port=port_max)
    port = int(port)

    run_script = os.path.join(shiny_dir, "run_rnaseq_results_explorer.sh")
    pidfile = "~/.rnaseq_shiny_{}.pid".format(port)
    logfile = "~/.rnaseq_shiny_{}.log".format(port)

    login_cmd = None
    if username is not None and len(str(username).strip()) > 0:
        login_cmd = "ssh {user}@{host}".format(user=username, host=server_host)
    server_cmd = (
        "PORT={port}; "
        "{cleanup}; "
        "nohup bash {script} {cfg} 0.0.0.0 $PORT > {log} 2>&1 < /dev/null & "
        "echo $! > {pid}"
    ).format(
        port=port,
        cleanup=_shiny_cleanup_shell_command(port_min=port_min, port_max=port_max),
        script=shlex.quote(run_script),
        cfg=shlex.quote(shiny_config_path),
        log=logfile,
        pid=pidfile
    )
    tunnel_cmd = None
    if username is not None and len(str(username).strip()) > 0:
        tunnel_cmd = "ssh -N -L {p}:localhost:{p} {u}@{h}".format(
            p=port,
            u=username,
            h=server_host
        )
    browser_url = "http://localhost:{}/".format(port)
    stop_cmd = _shiny_cleanup_shell_command(port=port)

    if after_login_only:
        if minimal_after_login:
            print("{}; bash {} {} 0.0.0.0 {} &".format(_shiny_cleanup_shell_command(port_min=port_min, port_max=port_max), run_script, shiny_config_path, port))
        else:
            print(server_cmd)
        if print_stop:
            print(stop_cmd)
    else:
        print(login_cmd)
        print(server_cmd)
        print(tunnel_cmd)
        print(browser_url)
        if print_stop:
            print(stop_cmd)

    return {
        "port": port,
        "login_command": login_cmd,
        "server_command": server_cmd,
        "tunnel_command": tunnel_cmd,
        "browser_url": browser_url,
        "stop_command": stop_cmd
    }


def _gseapy_cache_dir(outpath_pathway):
    cache_dir = os.path.join(os.path.dirname(outpath_pathway.rstrip('/')), "_cache")
    os.makedirs(cache_dir, exist_ok=True)
    return cache_dir

def _safe_gsea_name(value):
    value = os.path.basename(str(value).strip()) if os.path.exists(os.path.expanduser(str(value).strip())) else str(value).strip()
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value)
    return value.strip("_") or "gene_set"

def _parse_gmt_text(gmt_text, source_name):
    gene_sets = {}
    skipped = 0
    for line in str(gmt_text).splitlines():
        if len(line.strip()) == 0:
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            skipped += 1
            continue
        term = parts[0].strip()
        genes = [gene.strip() for gene in parts[2:] if len(gene.strip()) > 0]
        if len(term) == 0 or len(genes) == 0:
            skipped += 1
            continue
        gene_sets[term] = genes
    if skipped > 0:
        print("WARNING: Skipped "+str(skipped)+" malformed gene-set lines from "+str(source_name)+".")
    return gene_sets

def _load_gsea_gene_sets(geneset, outpath_pathway):
    geneset = str(geneset).strip()
    local_path = os.path.expanduser(geneset)
    if os.path.exists(local_path):
        with _open_text_maybe_gzip(local_path) as handle:
            gene_sets = _parse_gmt_text(handle.read(), local_path)
        if len(gene_sets) == 0:
            raise ValueError("No usable gene sets were found in "+local_path)
        print("Using local GMT gene set file: "+local_path+" ("+str(len(gene_sets))+" gene sets)")
        return gene_sets

    cache_dir = os.path.join(_gseapy_cache_dir(outpath_pathway), "gene_sets")
    os.makedirs(cache_dir, exist_ok=True)
    cache_path = os.path.join(cache_dir, _safe_gsea_name(geneset)+".gmt")
    if os.path.exists(cache_path) and os.path.getsize(cache_path) > 0:
        with open(cache_path, "r") as handle:
            gene_sets = _parse_gmt_text(handle.read(), cache_path)
        if len(gene_sets) > 0:
            print("Using cached gene set library: "+cache_path+" ("+str(len(gene_sets))+" gene sets)")
            return gene_sets

    url = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName="+urllib.parse.quote(geneset)
    try:
        with urllib.request.urlopen(url, timeout=120) as response:
            gmt_text = response.read().decode("utf-8")
    except Exception as exc:
        raise ValueError("Could not download gene set library '"+geneset+"' from Enrichr: "+str(exc))
    gene_sets = _parse_gmt_text(gmt_text, geneset)
    if len(gene_sets) == 0:
        raise ValueError("No usable gene sets were downloaded for '"+geneset+"'. Check the gene set name.")
    with open(cache_path, "w") as handle:
        handle.write(gmt_text)
    print("Using Enrichr gene set library: "+geneset+" ("+str(len(gene_sets))+" gene sets)")
    return gene_sets

def _packaged_mouse_human_ortholog_table():
    return os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        "reference",
        "mouse_human_orthologs_MGI.tsv"
    )

def _mouse_human_ortholog_table_candidates(cache_dir=None):
    script_dir = os.path.dirname(os.path.abspath(__file__))
    cwd = os.getcwd()
    raw_candidates = [
        os.environ.get("CSL_MOUSE_HUMAN_ORTHOLOGS", ""),
        _packaged_mouse_human_ortholog_table(),
        os.path.join(cwd, "..", "scripts_DoNotTouch", "reference", "mouse_human_orthologs_MGI.tsv"),
        os.path.join(cwd, "scripts_DoNotTouch", "reference", "mouse_human_orthologs_MGI.tsv"),
        os.path.join(script_dir, "..", "scripts_DoNotTouch", "reference", "mouse_human_orthologs_MGI.tsv"),
    ]
    if cache_dir is not None:
        raw_candidates.append(os.path.join(cache_dir, "mouse_human_orthologs_MGI.tsv"))
    seen = set()
    out = []
    for candidate in raw_candidates:
        if candidate is None:
            continue
        candidate = os.path.abspath(os.path.expanduser(str(candidate)))
        if len(candidate.strip()) == 0:
            continue
        expanded = [candidate]
        if os.path.isdir(candidate):
            expanded = [
                os.path.join(candidate, "mouse_human_orthologs_MGI.tsv"),
                os.path.join(candidate, "reference", "mouse_human_orthologs_MGI.tsv"),
                os.path.join(candidate, "..", "scripts_DoNotTouch", "reference", "mouse_human_orthologs_MGI.tsv"),
            ]
        for item in expanded:
            item = os.path.abspath(os.path.expanduser(str(item)))
            if item in seen:
                continue
            seen.add(item)
            out.append(item)
    return out

def _clean_ensembl_ids(values):
    return pd.Series(values, dtype="object").astype(str).str.replace(r"\.\d+$", "", regex=True)

def _looks_like_ensembl_gene_ids(values):
    labels = pd.Series(values, dtype="object").astype(str).str.strip()
    labels = labels[labels != ""]
    if labels.empty:
        return False
    ensembl_hits = labels.str.match(r"^ENS[A-Z]*G[0-9]+(\.\d+)?$").sum()
    return int(ensembl_hits) >= max(10, int(0.5 * len(labels)))

def _default_gtf_paths(genome):
    genome = str(genome).lower()
    paths = []
    if genome == "human":
        env_path = os.environ.get("CSL_HUMAN_GTF", "")
        selected_gtf = _rnaseq_reference("human").get("gtf", "")
        paths.extend([
            env_path,
            selected_gtf,
            "/grid/bsr/data/data/utama/genome/human_gencode50/gencode.v50.primary_assembly.annotation.gtf",
            "/grid/bsr/data/data/utama/genome/hg38_p13_gencode/gencode.v42.chr_patch_hapl_scaff.annotation.gtf",
            "/grid/bsr/data/data/utama/genome/hg38_p13_gencode/gencode.v42.annotation.gtf",
        ])
    elif genome == "mouse":
        env_path = os.environ.get("CSL_MOUSE_GTF", "")
        selected_gtf = _rnaseq_reference("mouse").get("gtf", "")
        paths.extend([
            env_path,
            selected_gtf,
            "/grid/bsr/data/data/utama/genome/mouse_gencodeM39/gencode.vM39.primary_assembly.annotation.gtf",
            "/grid/bsr/data/data/utama/genome/GRCm39_M29_gencode/gencode.vM29.annotation.gtf",
            "/grid/bsr/data/data/utama/genome/mm39_gencode/gencode.vM29.annotation.gtf",
        ])
    return [p for p in paths if p and os.path.exists(os.path.expanduser(p))]

def _open_text_maybe_gzip(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")

def _parse_gtf_attributes(attr_text):
    out = {}
    for key, value in re.findall(r'(\S+) "([^"]*)"', attr_text):
        out[key] = value
    return out

def _read_gtf_gene_map(genome):
    for gtf_path in _default_gtf_paths(genome):
        rows = []
        try:
            with _open_text_maybe_gzip(os.path.expanduser(gtf_path)) as handle:
                for line in handle:
                    if not line or line.startswith("#"):
                        continue
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) < 9 or fields[2] != "gene":
                        continue
                    attrs = _parse_gtf_attributes(fields[8])
                    gene_id = attrs.get("gene_id", "")
                    gene_name = attrs.get("gene_name", "")
                    if gene_id and gene_name:
                        rows.append((gene_id.split(".")[0], gene_name))
            if rows:
                df = pd.DataFrame(rows, columns=["ensembl_gene_id", "external_gene_name"]).drop_duplicates()
                print("Using local GTF gene map: "+gtf_path)
                return df
        except Exception as exc:
            print("WARNING: Could not read GTF gene map from "+gtf_path+": "+str(exc))
    return None

def _pick_column(df, candidates):
    normalized = {re.sub(r"[^a-z0-9]+", "", str(col).lower()): col for col in df.columns}
    for candidate in candidates:
        key = re.sub(r"[^a-z0-9]+", "", candidate.lower())
        if key in normalized:
            return normalized[key]
    return None

def _filter_gsea_orthologs(orth):
    mouse_counts = orth["mouse_gene_symbol"].value_counts()
    keep = orth["mouse_gene_symbol"].map(mouse_counts).eq(1)
    filtered = orth.loc[keep, :].copy()
    removed = len(orth) - len(filtered)
    print(
        "GSEA ortholog mapping: retained "
        + str(len(filtered))
        + " one-to-one or many-mouse-to-one-human mappings and excluded "
        + str(removed)
        + " mouse-to-many/many-to-many mappings."
    )
    return filtered

def _read_mouse_human_ortholog_table(cache_dir):
    candidates = _mouse_human_ortholog_table_candidates(cache_dir)
    missing_candidates = []
    mouse_symbol_names = [
        "mouse_gene_symbol", "mouse_symbol", "mgi_symbol", "marker_symbol",
        "external_gene_name", "mouse_gene_name"
    ]
    mouse_id_names = [
        "mouse_ensembl_gene_id", "mouse_gene_id", "ensembl_gene_id",
        "mmusculus_ensembl_gene_id"
    ]
    human_symbol_names = [
        "human_gene_symbol", "human_symbol", "hgnc_symbol", "human_gene_name",
        "hsapiens_homolog_associated_gene_name"
    ]

    for table_path in candidates:
        if not table_path:
            continue
        table_path = os.path.expanduser(table_path)
        if not os.path.exists(table_path):
            missing_candidates.append(table_path)
            continue
        try:
            if table_path.endswith(".csv"):
                orth = pd.read_csv(table_path)
            else:
                orth = pd.read_table(table_path)
            mouse_symbol_col = _pick_column(orth, mouse_symbol_names)
            mouse_id_col = _pick_column(orth, mouse_id_names)
            human_symbol_col = _pick_column(orth, human_symbol_names)
            if human_symbol_col is None or (mouse_symbol_col is None and mouse_id_col is None):
                print("WARNING: Ortholog table found but required columns were not recognized: "+table_path)
                continue
            out = pd.DataFrame()
            if mouse_symbol_col is not None:
                out["mouse_gene_symbol"] = orth[mouse_symbol_col]
            if mouse_id_col is not None:
                out["mouse_ensembl_gene_id"] = _clean_ensembl_ids(orth[mouse_id_col])
            out["human_gene_symbol"] = orth[human_symbol_col]
            out = out.dropna(subset=["human_gene_symbol"]).drop_duplicates()
            out["human_gene_symbol"] = out["human_gene_symbol"].astype(str).str.strip()
            if "mouse_gene_symbol" in out.columns:
                out = out.dropna(subset=["mouse_gene_symbol"])
                out["mouse_gene_symbol"] = out["mouse_gene_symbol"].astype(str).str.strip()
                out = out[out["mouse_gene_symbol"] != ""]
            out = out[out["human_gene_symbol"] != ""]
            print("Using mouse-human ortholog table: "+table_path)
            return _filter_gsea_orthologs(out)
        except Exception as exc:
            print("WARNING: Could not read mouse-human ortholog table "+table_path+": "+str(exc))
    if missing_candidates:
        print("WARNING: Mouse-human ortholog table was not found. Checked:")
        for candidate in missing_candidates:
            print("  "+candidate)
    return None

def _mouse_expression_with_symbols(gene_exp, feature):
    if feature == "gene_name":
        out = gene_exp.copy()
        out["mouse_gene_symbol"] = out.index
        return out
    gtf_map = _read_gtf_gene_map("mouse")
    if gtf_map is None:
        out = gene_exp.copy()
        out["mouse_ensembl_gene_id"] = out.index
        return out
    out = gene_exp.merge(gtf_map, how="left", left_index=True, right_on="ensembl_gene_id")
    out["mouse_ensembl_gene_id"] = out["ensembl_gene_id"]
    out["mouse_gene_symbol"] = out["external_gene_name"]
    mapped = out["mouse_gene_symbol"].notna().sum()
    print("GSEA gene labels: mapped "+str(mapped)+" mouse Ensembl IDs to mouse symbols using local GTF.")
    return out

def _map_mouse_expression_with_ortholog_table(gene_exp, feature, cache_dir):
    orth = _read_mouse_human_ortholog_table(cache_dir)
    if orth is None:
        return None
    mouse_exp = _mouse_expression_with_symbols(gene_exp, feature)
    if "mouse_ensembl_gene_id" in mouse_exp.columns and "mouse_ensembl_gene_id" in orth.columns:
        merged = mouse_exp.merge(orth, how="inner", on="mouse_ensembl_gene_id")
    elif "mouse_gene_symbol" in mouse_exp.columns and "mouse_gene_symbol" in orth.columns:
        merged = mouse_exp.merge(orth, how="inner", on="mouse_gene_symbol")
    else:
        return None
    merged["GENE"] = merged["human_gene_symbol"]
    mapped = merged["GENE"].notna().sum()
    print("GSEA gene labels: mapped "+str(mapped)+" mouse genes to human ortholog symbols using a local ortholog table.")
    return merged

def _collapse_gsea_expression(gene_exp_conv, sample_cols):
    gene_exp_conv = gene_exp_conv.dropna(subset=["GENE"])
    gene_exp_conv["GENE"] = gene_exp_conv["GENE"].astype(str).str.strip()
    gene_exp_conv = gene_exp_conv[gene_exp_conv["GENE"] != ""]
    for col in sample_cols:
        gene_exp_conv[col] = pd.to_numeric(gene_exp_conv[col], errors="coerce")
    gene_exp_conv = gene_exp_conv.dropna(subset=sample_cols, how="all")
    duplicate_gene_rows = int(gene_exp_conv.duplicated("GENE").sum())
    gene_exp_conv = gene_exp_conv.groupby("GENE", as_index=False)[sample_cols].mean()
    if duplicate_gene_rows > 0:
        print("GSEA gene labels: averaged "+str(duplicate_gene_rows)+" duplicate ortholog rows by human gene symbol.")
    gene_exp_conv.insert(1, "NAME", "na")
    return gene_exp_conv[["GENE", "NAME"] + sample_cols]

def _apply_description_gene_labels(gene_exp, description_labels, feature, genome=None, outpath_pathway=None):
    if description_labels is None:
        return gene_exp, feature
    if not _looks_like_ensembl_gene_ids(gene_exp.index):
        return gene_exp, feature

    labels = description_labels.reindex(gene_exp.index)
    labels = labels.astype("object").where(labels.notna(), "")
    labels = labels.astype(str).str.strip()
    labels = labels.replace({"nan": "", "None": "", "NA": "", "<NA>": ""})
    usable = labels != ""
    usable_count = int(usable.sum())
    if usable_count < 10:
        print("WARNING: DESCRIPTION column was present but had too few usable gene labels for GSEA.")
        return gene_exp, feature

    if str(genome).strip().lower() == "mouse":
        cache_dir = _gseapy_cache_dir(outpath_pathway) if outpath_pathway is not None else None
        orth = _read_mouse_human_ortholog_table(cache_dir)
        if orth is None or "mouse_gene_symbol" not in orth.columns:
            print("WARNING: Could not validate DESCRIPTION labels against the mouse ortholog table; keeping Ensembl IDs for GTF conversion.")
            return gene_exp, feature
        mouse_symbols = set(orth["mouse_gene_symbol"].astype(str))
        overlap = int(labels.loc[usable].isin(mouse_symbols).sum())
        if overlap < 10:
            print(
                "WARNING: DESCRIPTION labels matched only "
                + str(overlap)
                + " mouse ortholog symbols; keeping Ensembl IDs for GTF conversion."
            )
            return gene_exp, feature
        print("GSEA gene labels: DESCRIPTION column matched "+str(overlap)+" mouse ortholog symbols.")

    out = gene_exp.loc[usable].copy()
    out.index = labels.loc[usable]
    print("GSEA gene labels: using DESCRIPTION column for "+str(usable_count)+" gene labels.")
    return out, "gene_name"

def _prepare_gseapy_expression(gene_exp, genome, feature, outpath_pathway):
    genome = str(genome).strip().lower()
    feature = str(feature).strip().lower()
    cache_dir = _gseapy_cache_dir(outpath_pathway)
    sample_cols = list(gene_exp.columns)
    gene_exp = gene_exp.copy()
    gene_exp.index = gene_exp.index.astype(str)
    index_is_ensembl = _looks_like_ensembl_gene_ids(gene_exp.index)
    if index_is_ensembl:
        gene_exp.index = _clean_ensembl_ids(gene_exp.index).values
        feature = "gene_id"
    else:
        if feature == "gene_id":
            print("GSEA gene labels: normalized-counts row labels do not look like Ensembl IDs; using them as gene symbols.")
        feature = "gene_name"

    if genome == "human" and feature == "gene_name":
        gene_exp_conv = gene_exp.copy()
        gene_exp_conv["GENE"] = gene_exp_conv.index
        print("GSEA gene labels: using human gene symbols directly.")
        return _collapse_gsea_expression(gene_exp_conv, sample_cols)

    if genome == "human" and feature == "gene_id":
        gtf_map = _read_gtf_gene_map("human")
        if gtf_map is not None:
            gene_exp_conv = gene_exp.merge(gtf_map, how="left", left_index=True, right_on="ensembl_gene_id")
            gene_exp_conv["GENE"] = gene_exp_conv["external_gene_name"]
            mapped = gene_exp_conv["GENE"].notna().sum()
            print("GSEA gene labels: mapped "+str(mapped)+" human Ensembl IDs to symbols using local GTF.")
        else:
            gene_exp_conv = gene_exp.copy()
            gene_exp_conv["GENE"] = gene_exp_conv.index
            print("WARNING: No human GTF map found; using Ensembl IDs for GSEA.")
        return _collapse_gsea_expression(gene_exp_conv, sample_cols)

    if genome == "mouse":
        gene_exp_conv = _map_mouse_expression_with_ortholog_table(gene_exp, feature, cache_dir)
        if gene_exp_conv is not None and gene_exp_conv["GENE"].notna().sum() > 0:
            return _collapse_gsea_expression(gene_exp_conv, sample_cols)
        raise ValueError(
            "Mouse-to-human ortholog mapping failed. The bundled MGI table is required, "
            "and Ensembl-ID count rows also need either a DESCRIPTION gene-symbol column "
            "or a readable mouse GTF for Ensembl-to-symbol conversion."
        )

    gene_exp_conv = gene_exp.copy()
    gene_exp_conv["GENE"] = gene_exp_conv.index
    print("WARNING: Genome '"+str(genome)+"' not recognized for pathway gene mapping; using input gene labels directly.")
    return _collapse_gsea_expression(gene_exp_conv, sample_cols)

GSEAPY_GENESET_OPTIONS = [
    "MSigDB_Hallmark_2020",
    "KEGG_2021_Human",
    "GO_Biological_Process_2025",
    "Reactome_Pathways_2024",
    "ARCHS4_TFs_Coexp",
    "ENCODE_TF_ChIP-seq_2015",
    "ENCODE_Histone_Modifications_2015",
    "FANTOM6_lncRNA_KD_DEGs",
    "miRTarBase_2017",
    "TRANSFAC_and_JASPAR_PWMs",
    "GTEx_Tissues_V8_2023",
    "CellMarker_2024",
    "Cancer_Cell_Line_Encyclopedia",
    "ClinVar_2019",
    "GTEx_Aging_Signatures_2021",
    "Proteomics_Drug_Atlas_2023",
]

def _gseapy_gene_set_prompt():
    options = pd.Series(GSEAPY_GENESET_OPTIONS, name="Gene set database")

    while True:
        print("========================================")
        print("Specify gene set database or full path to a local .gmt file:")
        print("Index")
        print(options)
        print("========================================")
        print("Type an index from the list above, or type a gene set database / full path to a local .gmt file:")
        geneset = os.path.expanduser(input().strip())
        if len(geneset) == 0:
            print("Please type a gene set index, gene set database name, or local .gmt path.")
            continue
        if geneset.isdigit():
            geneset_index = int(geneset)
            if geneset_index >= 0 and geneset_index < len(GSEAPY_GENESET_OPTIONS):
                return GSEAPY_GENESET_OPTIONS[geneset_index]
            print("Please choose an index between 0 and "+str(len(GSEAPY_GENESET_OPTIONS)-1)+".")
            continue
        return geneset
    
def _gseapy_comparison_from_config():
    refcond_saved = str(_config_value("refcond", "")).strip()
    compared_saved = str(_config_value("compared", "")).strip()

    print("========================================")
    print("Which phenotype/condition/replicate/batch should be the reference/baseline?(e.g control)")
    if len(refcond_saved) > 0:
        print("Press enter/return to use saved reference/baseline: "+refcond_saved)
    refcond = input().strip()
    if len(refcond) == 0:
        refcond = refcond_saved

    print("========================================")
    print("Which phenotype/condition/replicate/batch to compare?(e.g treated)")
    if len(compared_saved) > 0:
        print("Press enter/return to use saved comparison: "+compared_saved)
    compared = input().strip()
    if len(compared) == 0:
        compared = compared_saved

    _save_config_updates(refcond=refcond, compared=compared)
    return str(refcond), str(compared)

def gseapy_Prep():

    global project_name
    global res_dir

    refcond, compared = _gseapy_comparison_from_config()
    outpath_pathway = res_dir+project_name+"/data/gseapy/"+compared+'_vs_'+refcond+"/"
    os.makedirs(outpath_pathway,exist_ok=True)
    print("GSEApy results are stored in "+outpath_pathway)

    geneset = _gseapy_gene_set_prompt()
    return geneset,outpath_pathway

def gseapy_PrepDirect():

    global project_name
    global res_dir

    refcond, compared = _gseapy_comparison_from_config()
    outpath_pathway = res_dir+project_name+"/data/gseapy/"+compared+'_vs_'+refcond+"/"
    os.makedirs(outpath_pathway,exist_ok=True)
    print("GSEApy results are stored in "+outpath_pathway)

    genome = _saved_or_prompt("genome", "Specify genome:(e.g human, mouse, etc)")
    feature = "auto"
    print("GSEA gene labels will be auto-detected from the normalized counts row names.")

    inpath_design = _config_value("inpath_design", "")
    if len(str(inpath_design).strip()) == 0:
        inpath_design = _saved_or_prompt("inpath_design",
                                         "Specify the path to folder containing design_matrix.txt used for DE:",
                                         example=example_directory("rna", "manifest"),
                                         normalize_dir=False)
    inpath_design = _as_config_dir(inpath_design)

    outpath = _config_value("outpath_deseq2", res_dir+project_name+"/data/deseq2/")
    if len(str(outpath).strip()) > 0:
        print("Using saved/default DESeq2 normalized-counts folder: "+str(outpath))
    else:
        outpath = _saved_or_prompt("outpath_deseq2",
                                   "Specify the path to folder containing normalized counts from DE:",
                                   normalize_dir=False)
    outpath = _as_config_dir(outpath)

    geneset = _gseapy_gene_set_prompt()
    _save_config_updates(genome=genome,
                         feature=feature,
                         inpath_design=inpath_design,
                         outpath_deseq2=outpath,
                         refcond=refcond,
                         compared=compared)

    return geneset,genome,feature,_with_slash(inpath_design),_with_slash(outpath),outpath_pathway,refcond,compared

def gseapy_wald_pathways(geneset, genome, feature, deseq_dir, output_dir, reference, comparison):
    """Use the signed Wald test from the fitted contrast, including its covariates."""
    stem = comparison + "_vs_" + reference + "(ref).txt"
    results = pd.read_table(os.path.join(deseq_dir, "DEG_" + stem), index_col=0)
    if "stat" not in results or "pvalue" not in results:
        raise ValueError("Re-run DESeq2 for this comparison to produce signed Wald statistics.")
    scores = pd.to_numeric(results["stat"], errors="coerce")
    tested = scores.notna() & scores.abs().lt(float("inf")) & results["pvalue"].notna()
    ranks = scores[tested].to_frame("Wald")
    mapped = _prepare_gseapy_expression(ranks, genome, feature, output_dir)
    ranks = mapped[["GENE", "Wald"]].dropna().sort_values(["Wald", "GENE"], ascending=[False, True])
    if len(ranks) < 15 or ranks.Wald.nunique() < 2:
        raise ValueError("Too few mapped genes or distinct Wald statistics for preranked GSEA.")
    library = _load_gsea_gene_sets(geneset, output_dir)
    run = gp.prerank(rnk=ranks, gene_sets=library, outdir=output_dir, min_size=15,
                     max_size=500, permutation_num=1000, threads=4, seed=8, ascending=False)
    pathways = run.res2d.copy()
    for column in ["FDR q-val", "NES", "NOM p-val"]:
        pathways[column] = pd.to_numeric(pathways[column], errors="raise")
    pathways = pathways.sort_values(["FDR q-val", "Term"])
    pathways["Ranking"] = "DESeq2 Wald statistic"
    dest = os.path.join(output_dir, "report.gseapy." + _safe_gsea_name(geneset) + ".csv")
    pathways.to_csv(dest, index=False)
    return pathways


def gseapy_RunPathway(geneset,genome,feature,inpath_design,outpath,outpath_pathway,refcond,compared):
    
    global project_name
    
    design = pd.read_table(inpath_design+'/design_matrix.txt',index_col=0)
    vardesign = design.T.loc[( (design.T==refcond) | (design.T==compared) ).any(axis=1),:].T.columns[0]
    #vardesign = design.T[(design.T.iloc[:,0]==refcond) | (design.T.iloc[:,0]==compared)].T.columns[0]
    design = design.loc[design[vardesign].isin([refcond,compared]),:]
    class_vector = list(design[vardesign])
    gene_exp = pd.read_table(outpath+'/normalized_counts_'+compared+'_vs_'+refcond+'(ref).txt',index_col=0)
    description_labels = gene_exp["DESCRIPTION"] if "DESCRIPTION" in gene_exp.columns else None
    gene_exp = gene_exp.drop(['DESCRIPTION'],axis=1,errors='ignore')
    missing_samples = [sample for sample in design.index if sample not in gene_exp.columns]
    if missing_samples:
        raise ValueError("Normalized counts file is missing samples from design matrix: "+", ".join(missing_samples))
    gene_exp = gene_exp[list(design.index)]
    gene_exp, feature = _apply_description_gene_labels(gene_exp, description_labels, feature, genome, outpath_pathway)
    gene_exp_conv = _prepare_gseapy_expression(gene_exp,genome,feature,outpath_pathway)

    if gene_exp_conv.shape[0] < 10:
        raise ValueError("Too few genes remained after pathway gene mapping ("+str(gene_exp_conv.shape[0])+"). Check genome/feature settings.")

    #############################
    
    gene_sets_for_gsea = _load_gsea_gene_sets(geneset, outpath_pathway)
    geneset_label = _safe_gsea_name(geneset)

    gs = GSEA(data=gene_exp_conv,
         gene_sets=gene_sets_for_gsea,
         classes = class_vector, # cls=class_vector
         # set permutation_type to phenotype if samples >=15
         permutation_type='gene_set',
         permutation_num=1000, # reduce number to speed up test
         outdir=outpath_pathway,
         method='signal_to_noise',
         threads=4, seed= 8)
    
    gs.pheno_pos = compared
    gs.pheno_neg = refcond
    gs_res = gs.run()

    pathways = pd.read_csv(outpath_pathway+'/gseapy.gene_set.gsea.report.csv',index_col=None)
    pathways = pathways.sort_values(by=['FDR q-val'])
    pathways.to_csv(outpath_pathway+'/report.gseapy.'+geneset_label+'.csv',index=None)
    terms = pathways.Term

    return gs,gs_res,pathways,terms,project_name

def gseapy_DotPlot(outpath_pathway,pathways,geneset):
    if "Ranking" in pathways.columns:
        # Keep the historical artifact name used by the RNA results explorer.
        import textwrap
        featured = pathways.nsmallest(10, "FDR q-val").sort_values("NES")
        labels = [textwrap.fill(str(term).replace("_", " "), 44) for term in featured.Term]
        fig, ax = plt.subplots(figsize=(8, 2 + .65 * len(featured)))
        ax.barh(range(len(featured)), featured.NES,
                color=["#b74924" if score > 0 else "#21669a" for score in featured.NES])
        ax.set_yticks(range(len(featured)))
        ax.set_yticklabels(labels)
        ax.axvline(0, color="#475569", linewidth=.8)
        ax.set_xlabel("Normalized enrichment score (NES)")
        ax.set_title(_safe_gsea_name(geneset).replace("_", " "), loc="left")
        for spine in ["top", "right", "left"]:
            ax.spines[spine].set_visible(False)
        fig.tight_layout()
        fig.savefig(os.path.join(outpath_pathway, "DotPlot_Top10." + _safe_gsea_name(geneset) + ".png"), dpi=200)
        plt.close(fig)
        return ax
    
    # to save your figure, make sure that ``ofname`` is not None
    dot = dotplot(pathways,
             column="FDR q-val",
             title=geneset,
             cmap=plt.cm.YlOrRd,
             size=8,
             ofname=outpath_pathway+"DotPlot_Top10."+geneset+'.png',
             figsize=(4,5), cutoff=1)
    dot = dotplot(pathways,
             column="FDR q-val",
             title=geneset,
             cmap=plt.cm.YlOrRd,
             size=8,
             figsize=(4,5), cutoff=1)
    
    return dot

def _gseapy_pathway_index_prompt(pathways, plot_type):
    if pathways is None or len(pathways) == 0:
        raise ValueError("No GSEA pathways are available to plot.")
    display_cols = [col for col in ["Term", "NES", "FDR q-val"] if col in pathways.columns]
    pathway_index = pathways.loc[:, display_cols].reset_index(drop=True)

    while True:
        print("Here's the list of GSEA pathways:")
        print("Index")
        print(pathway_index)
        print("========================================")
        print("Specify index to visualize "+plot_type+" plot of a selected pathway:(e.g 0)")
        index_raw = input().strip()
        try:
            index_files = int(index_raw)
        except ValueError:
            print("Please type a numeric pathway index.")
            continue
        if index_files >= 0 and index_files < len(pathway_index):
            return index_files
        print("Please choose an index between 0 and "+str(len(pathway_index)-1)+".")

def gseapy_EnrichPlot(pathways,gs):

    terms = pathways.Term.reset_index(drop=True)
    index_files = _gseapy_pathway_index_prompt(pathways, "Enrichment")

    enrich = gs.plot(terms[index_files]) # If choosing only 1 pathway

    return enrich

def gseapy_heatmap(pathways,gs):

    terms = pathways.Term.reset_index(drop=True)
    index_files = _gseapy_pathway_index_prompt(pathways, "Heatmap")

    genes = pathways.Lead_genes.reset_index(drop=True)[index_files].split(";")
    # Make sure that ``ofname`` is not None, if you want to save your figure to disk
    heatgsea = heatmap(df = gs.heatmat.loc[genes], z_score=0, title=terms[index_files], figsize=(14,4))

    return heatgsea

def visualization_PrepDirect():
    
    inpath_design = _saved_or_prompt("inpath_design",
                                     "Specify the path to folder containing design_matrix.txt used for DE:",
                                     example=example_directory("rna", "manifest"))
    outpath = _saved_or_prompt("outpath_deseq2",
                               "Specify the path to folder containing DESeq2 results:",
                               default=res_dir+project_name+"/data/deseq2/")
    refcond, compared = _gseapy_comparison_from_config()
    _save_config_updates(inpath_design=inpath_design, outpath_deseq2=outpath, refcond=refcond, compared=compared)
    return _with_slash(inpath_design),_with_slash(outpath),refcond,compared
    
def visualization_heatmap(inpath_design,outpath,refcond,compared):

    print("Provide path to folder containing genelist.txt (max 50 genes). To plot the top 50 differential genes from DESeq2 instead, type 'top50'")
    genepath = input()
    if genepath == "top50":
        genelist = pd.read_table(outpath+'/DEG_'+compared+'_vs_'+refcond+'(ref).txt',index_col=0)
        genes = genelist.index[:50]
    else:
        genelist = pd.read_table(genepath+'/genelist.txt',index_col=0,header=None)
        genes = genelist.index[:50]
    
    design = pd.read_table(inpath_design+"/design_matrix.txt",index_col=0)
    design = design.iloc[:,:len(design.columns)-1]
    count_norm = pd.read_table(outpath+'/normalized_counts_'+compared+'_vs_'+refcond+'(ref).txt',index_col=0)
    count_norm = count_norm.drop(['DESCRIPTION'],axis=1)
    count_norm_sig = count_norm[count_norm.index.isin(genes)]
    plt.rcParams['figure.dpi'] = 300
    plt.rcParams['savefig.dpi'] = 300 
    for i in range(len(design.columns)):
        lut = dict(zip(design.iloc[:,i].unique(), sns.color_palette("Pastel2")))
        col_colors = design.iloc[:,i].map(lut)
        heat = sns.clustermap(count_norm_sig,z_score=0,cmap='vlag',col_colors=col_colors)
        heat.savefig(outpath+"/heatmap_"+design.columns[i]+"_"+compared+'_vs_'+refcond+'(ref).png')

    return heat

def visualization_pca(design_var):

    global project_name
    global res_dir
    
    outpath = res_dir+project_name+"/data/deseq2/"
    
    print("Here's the list of phenotype/condition/replicate/batch:")
    print("Index")
    design_var = pd.DataFrame(design_var)
    print(design_var)
    print("==================================")
    print("Which index of phenotype/condition/replicate/batch to view PC plot?")
    inpca = int(input())
    
    return outpath+"/",inpca,design_var
