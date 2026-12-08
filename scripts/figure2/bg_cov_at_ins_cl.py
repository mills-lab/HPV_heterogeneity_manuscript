import os
import pickle
import numpy as np
import pandas as pd
import re 
# #read final searcHPV data
# def readData(path):
#     samples = os.listdir(path)
#     selectedNewContig = {}
#     sampleWithFusions = 0
#     for sample in samples:
#         if 'Sample_' in sample:
#             resPath = f"{path}/{sample}/call_fusion_virus/HPVfusionPointContig.txt"
#             resdicPath = f"{path}/{sample}/call_fusion_virus/filteredSelectedContig.pickle"
#             #print(resPath)
#             if not os.path.isfile(resdicPath):
#                 print(sample)
#             else:
#                 with open(resdicPath,'rb') as resDicFile:
#                     resDic = pickle.load(resDicFile)

#                     selectedNewContig[sample] = resDic
#                 sampleWithFusions += 1
#     return selectedNewContig

# path1 = '/home/wenjingu/scratch/HPV_fusion/targeted_exom/our_res/TCS_res/'
# batch1 = readData(path1)   

# def add_batch(all_dic,batch):
#     for key,value in batch.items():
#         all_dic[key] = value
#     return all_dic

# all_dic = {}
# add_dic = add_batch(all_dic,batch1)


# ann = '/nfs/turbo/remillsscr/wenjingu/HPV_fusion/targeted_exom/our_pip/newVersion/analysis/script_for_big_paper/Figure1/Sup_1_QC_nanopore_samples.xlsx'
# annDf = pd.read_excel(ann,sheet_name='QC_nanopore_hg38')
# patientResDic = {}
# not_in_list = []
# sampleInvolveList = []
# for sample in all_dic:
#     is_tumor = False
#     not_in = True
#     i = 0
#     #print(sample)
#     for seqID in annDf['TCS ID']:
#         if sample.replace('Sample_','') == str(seqID):
            
#             is_tumor = True
#             not_in = False
#             sampleInvolveList.append(sample)
#             if sample not in patientResDic:
#                 patientResDic[str(seqID)] = []
#             for site in all_dic[sample]:
#                 patientResDic[str(seqID)].append(site)
#         i += 1
    
#     if not_in:
#         not_in_list.append(sample)

     
# def normalizeCov(file,bgCov,targetChro,start,end,output):
#     targetRegion = []
#     with open(file) as inputFile:
#         with open(output,'w') as outputFile:
#             outputFile.write(f'chro\tsite\tnewCov\n')
#             for row in inputFile:
#                 #print(row)
#                 if row != '':
#                     chro = row.split('\t')[0]
#                     site = row.split('\t')[1]
#                     cov = row.split('\t')[2]
#                     newCov = 2*int(cov)/bgCov
#                     if chro == targetChro and int(site) >= start and int(site) <= end:
#                         print(file,chro,site,newCov)
#                         outputFile.write(f'{chro}\t{site}\t{newCov}\n')
#                         targetRegion.append([chro,int(site),newCov])
#     return targetRegion

# #load bgCov
# #distribution plot
# readDepth = "/home/wenjingu/remillsscr/HPV_fusion/targeted_exom/our_pip/newVersion/normReadDepth/readDepthAll.txt"
# readNum = "/home/wenjingu/remillsscr/HPV_fusion/targeted_exom/our_pip/newVersion/normReadDepth/readNumAll.txt"
# depthDic = {}
# geneLengthDic = {}
# geneNumberDic = {}
# with open(readDepth) as input1:
#     rows = input1.read().rstrip().split('\n')
#     for row in rows:
#         gene = row.split('\t')[0]
#         depthList = row.split('\t')[1].split(',')
#         depthDic[gene] = depthList
#         lengthList = row.split('\t')[2].split(',')
#         geneLengthDic[gene] = lengthList
# with open(readNum) as input2:
#     rows = input2.read().rstrip().split('\n')
#     for row in rows:
#         gene = row.split('\t')[0]
#         readNumList = row.split('\t')[1]
#         geneNumberDic[gene] = readNumList

# MAP2K4 = {}
# for gene in depthDic:
#     if int(geneLengthDic[gene][2]) == 0 or int(geneNumberDic[gene]) == 0:
#         print(gene,int(depthDic[gene][2]),int(geneLengthDic[gene][2]),int(geneNumberDic[gene]))
#     else:
#         MAP2K4['Sample_'+gene] = int(depthDic[gene][2])/int(geneLengthDic[gene][2])
    

# for sample in sampleInvolveList:
#     for site in all_dic[sample]:
#         chro = site.split('.')[0]
#         ins = site.split('.')[1]
#         file = f'/home/wenjingu/scratch/HPV_fusion/targeted_exom/our_res/readDepth/{sample}_read_depth.txt'
#         outputFilePath = f'/home/wenjingu/scratch/HPV_fusion/targeted_exom/our_res/clusterReadDepth/{sample}/'
#         if not os.path.exists(outputFilePath):
#             os.mkdir(outputFilePath)
#         outputFile = f'{outputFilePath}/{ins}_read_depth.txt'
#         start = int(ins)-50
#         end = int(ins)+50
#         targetRegion = normalizeCov(file,MAP2K4[sample],chro,start,end,outputFile)
#         #print(targetRegion)

####used for Ultima_TCS_samples
import os
import pickle


# ============================================================
# User-defined paths
# ============================================================

SEARCHHPV_DIR = (
    "/scratch/chadbren_root/chadbren99/ppxinyi/15361/orignial_fastq_searcHPV_result2makeup"
)

READ_DEPTH_DIR = (
    "/scratch/chadbren_root/chadbren99/ppxinyi/15361/orignial_fastq_searcHPV_result2makeup/readDepth"
)

OUTPUT_DIR = (
    "clusterReadDepth2"
)

READ_DEPTH_SUMMARY = (
    "/scratch/chadbren_root/chadbren99/ppxinyi/15361/orignial_fastq_searcHPV_result2makeup/readDepthAll.txt"
)

READ_NUMBER_SUMMARY = (
    "/scratch/chadbren_root/chadbren99/ppxinyi/15361/orignial_fastq_searcHPV_result2makeup/readNumAll.txt"
)

SAMPLE_LIST_FILE = (
    "/scratch/chadbren_root/chadbren99/ppxinyi/15361/orignial_fastq_searcHPV_result2makeup/sample.txt"
)

WINDOW = 50


# ============================================================
# Read the list of 10 samples
# ============================================================

def read_sample_list(file):
    sample_list = []

    with open(file) as input_file:
        for row in input_file:
            sample = row.strip()

            if not sample:
                continue

            # Allow either 001 or Sample_001 in the list
            if sample.startswith("Sample_"):
                sample = sample[len("Sample_"):]

            sample_list.append(sample)

    return sample_list


sampleInvolveList = read_sample_list(SAMPLE_LIST_FILE)

print("Samples to process:")

for sample in sampleInvolveList:
    print(sample)

print("Number of samples:", len(sampleInvolveList))

if len(sampleInvolveList) != 13:
    print(
        f"[WARNING] The sample list contains "
        f"{len(sampleInvolveList)} samples instead of 13."
    )


# ============================================================
# Read filtered searcHPV integration results
# ============================================================

def readData(path, selected_samples):
    selectedNewContig = {}

    for sample in selected_samples:
        sample_dir_hpv16 = os.path.join(path, f"{sample}_hpv16")

        resdicPath = os.path.join(
            sample_dir_hpv16,
            "call_fusion_virus",
            "filteredSelectedContig.pickle"
        )

        if not os.path.isfile(resdicPath):
            print(
                f"[WARNING] Missing integration result: "
                f"{resdicPath}"
            )
            continue

        with open(resdicPath, "rb") as resDicFile:
            resDic = pickle.load(resDicFile)

        selectedNewContig[sample] = resDic

        print(
            f"[INFO] {sample}: "
            f"{len(resDic)} integration sites"
        )

    return selectedNewContig


all_dic = readData(
    SEARCHHPV_DIR,
    sampleInvolveList
)


# ============================================================
# Normalize coverage in an integration-site window
# ============================================================

def normalizeCov(
    file,
    bgCov,
    targetChro,
    start,
    end,
    output
):
    targetRegion = []

    with open(file) as inputFile:
        with open(output, "w") as outputFile:

            outputFile.write(
                "chro\tsite\tnewCov\n"
            )

            for row in inputFile:

                row = row.strip()

                if not row:
                    continue

                columns = row.split("\t")

                if len(columns) < 3:
                    continue

                chro = columns[0]
                site = int(columns[1])
                cov = int(columns[2])

                if (
                    chro == targetChro
                    and site >= start
                    and site <= end
                ):
                    newCov = 2 * cov / bgCov

                    print(
                        file,
                        chro,
                        site,
                        newCov
                    )

                    outputFile.write(
                        f"{chro}\t"
                        f"{site}\t"
                        f"{newCov}\n"
                    )

                    targetRegion.append(
                        [chro, site, newCov]
                    )

    return targetRegion


# ============================================================
# Load background-coverage summaries
# ============================================================

depthDic = {}
geneLengthDic = {}
geneNumberDic = {}


with open(READ_DEPTH_SUMMARY) as input1:

    for row in input1:

        row = row.strip()

        if not row:
            continue

        columns = row.split("\t")

        gene = columns[0]
        depthList = columns[1].split(",")
        lengthList = columns[2].split(",")

        depthDic[gene] = depthList
        geneLengthDic[gene] = lengthList


with open(READ_NUMBER_SUMMARY) as input2:

    for row in input2:

        row = row.strip()

        if not row:
            continue

        columns = row.split("\t")

        gene = columns[0]
        readNumList = columns[1]

        geneNumberDic[gene] = readNumList


# ============================================================
# Calculate MAP2K4 average background coverage
#
# Index:
# 0 = E2F2
# 1 = CD52
# 2 = MAP2K4
# 3 = PPM1D
# ============================================================

MAP2K4 = {}

for gene in depthDic:

    if gene not in geneLengthDic:
        print(
            f"[WARNING] Missing gene-length data: {gene}"
        )
        continue

    if gene not in geneNumberDic:
        print(
            f"[WARNING] Missing read-number data: {gene}"
        )
        continue

    map2k4_total_depth = int(
        depthDic[gene][2]
    )

    map2k4_covered_length = int(
        geneLengthDic[gene][2]
    )

    sample_read_number = int(
        geneNumberDic[gene]
    )

    if (
        map2k4_covered_length == 0
        or sample_read_number == 0
    ):
        print(
            f"[WARNING] Cannot calculate MAP2K4 "
            f"background for {gene}: "
            f"total_depth={map2k4_total_depth}, "
            f"covered_length={map2k4_covered_length}, "
            f"read_number={sample_read_number}"
        )

        continue

    sample_name = gene

    MAP2K4[sample_name] = (
        map2k4_total_depth
        / map2k4_covered_length
    )

    print(
        f"[INFO] {sample_name}: "
        f"MAP2K4 average depth = "
        f"{MAP2K4[sample_name]:.4f}"
    )


# ============================================================
# Calculate normalized coverage around each integration site
# ============================================================

os.makedirs(
    OUTPUT_DIR,
    exist_ok=True
)


for sample in sampleInvolveList:

    if sample not in all_dic:
        print(
            f"[WARNING] No searcHPV result for {sample}. "
            f"Skipping."
        )
        continue

    if sample not in MAP2K4:
        print(
            f"[WARNING] No MAP2K4 background coverage "
            f"for {sample}. Skipping."
        )
        continue

    read_depth_file = os.path.join(
        READ_DEPTH_DIR,
        f"{sample}_read_depth.txt"
    )

    if not os.path.isfile(read_depth_file):
        print(
            f"[WARNING] Missing read-depth file: "
            f"{read_depth_file}"
        )
        continue

    sample_output_dir = os.path.join(
        OUTPUT_DIR,
        sample
    )

    os.makedirs(
        sample_output_dir,
        exist_ok=True
    )

    print("========================================")
    print("Processing sample:", sample)
    print("Integration sites:", len(all_dic[sample]))
    print("MAP2K4 background:", MAP2K4[sample])
    print("========================================")

    for site in all_dic[sample]:

        # Expected site format: chromosome.position
        # Example: 17.12345678
        site_parts = str(site).split(".")

        if len(site_parts) < 2:
            print(
                f"[WARNING] Invalid integration-site "
                f"format: {site}"
            )
            continue

        chro = site_parts[0]
        ins = site_parts[1]

        try:
            integration_position = int(ins)
        except ValueError:
            print(
                f"[WARNING] Invalid position: {site}"
            )
            continue

        start = integration_position - WINDOW
        end = integration_position + WINDOW

        if start < 1:
            start = 1

        # Include chromosome in the filename to prevent
        # overwriting sites with the same coordinate.
        output_file = os.path.join(
            sample_output_dir,
            f"{integration_position}_read_depth.txt"
        )

        targetRegion = normalizeCov(
            file=read_depth_file,
            bgCov=MAP2K4[sample],
            targetChro=chro,
            start=start,
            end=end,
            output=output_file
        )

        print(
            f"[INFO] {sample} {chro}:{integration_position} "
            f"output positions: {len(targetRegion)}"
        )

        print(
            f"[INFO] Output: {output_file}"
        )


print("All samples finished.")