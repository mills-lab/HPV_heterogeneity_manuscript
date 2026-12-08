import pandas as pd
import pickle
import os
from collections import Counter
import re
import matplotlib.pyplot as plt
import numpy as np
import matplotlib
import pysam
import statistics

def backgroundGene(file):
    bgCovList = [0,0,0,0]
    bgLenList = [0,0,0,0]
    with open(file) as output:
        for row in output:
            #print(row)
            if row != '':
                chro = row.split('\t')[0]
                site = row.split('\t')[1]
                cov = row.split('\t')[2]
                #E2F2
                if chro  == '1' and int(site) >= 23506438 and int(site) <= 23531233:
                    bgCovList[0] += int(cov)
                    bgLenList[0] += 1
                #CD52
                if chro == '1' and int(site) >= 26317958 and int(site) <= 26320523:
                    bgCovList[1] += int(cov)
                    bgLenList[1] += 1
                #MAP2K4
                if chro == '17' and int(site) >= 12020877 and int(site) <= 12143828:
                    bgCovList[2] += int(cov)
                    bgLenList[2] += 1
                #PPM1D
                if chro == '17' and int(site) >= 60600193 and int(site) <= 60666280:
                    bgCovList[3] += int(cov)
                    bgLenList[3] += 1
    return bgCovList,bgLenList


path = '/scratch/chadbren_root/chadbren99/ppxinyi/15361/orignial_fastq_searcHPV_result2makeup/readDepth/'
files = os.listdir(path)
readDepthFile = '/scratch/chadbren_root/chadbren99/ppxinyi/15361/orignial_fastq_searcHPV_result2makeup/readDepthAll.txt'
with open(readDepthFile,'w') as output:
    for file in files:
        if '_read_depth.txt' in file:
            sample = file.removesuffix("_read_depth.txt")
            #print(sample)
            bgCovList,bgLenList = backgroundGene(path + file)
            covList = []
            for each in bgCovList:
                covList.append(str(each))
            lenList = []
            for each in bgLenList:
                lenList.append(str(each))
            covList = ','.join(covList)
            lenList = ','.join(lenList)
            output.write(f'{sample}\t{covList}\t{lenList}\n')

#read numbers
def readNumbers(file):
    target = 9
    num = 0
    with open(file) as output:
        i = 0
        for row in output:
            if i == target:
                num = int(row.split(':')[1].strip())
            i += 1
    return num

path = '/scratch/chadbren_root/chadbren99/ppxinyi/15361/orignial_fastq_searcHPV_result2makeup/readDepth/'
files = os.listdir(path)
readNumFile = '/scratch/chadbren_root/chadbren99/ppxinyi/15361/orignial_fastq_searcHPV_result2makeup/readNumAll.txt'
with open(readNumFile,'w') as output:
    for file in files:
        if '_stats.txt' in file:
            sample = file.removesuffix("_stats.txt")
            num = readNumbers(path + file)
            output.write(f'{sample}\t{str(num)}\n')
            
        
        
        