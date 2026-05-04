#!/usr/bin/env python

import sys, os, re, tempfile, csv, pysam, json, binascii, argparse, subprocess, gzip
import sqlite3
import pandas as pd
import pyranges as pr
import numpy as np
from time import gmtime, strftime
from cyvcf2 import VCF
from pathlib import Path
import code
import os


parser = argparse.ArgumentParser(description='Filter CNVs')
parser.add_argument('--ploidy',required=True,type=str,help='ploidy tsv from wakhan')
parser.add_argument('-i','--wakhan_dir',required=True,type=str,help='wakhan output dir')

args = parser.parse_args()



ploidy=pd.read_csv(args.ploidy, sep="\t")
model=ploidy['repository_name'].to_list()[0]
sample=args.ploidy.split('.')[0]

clonal_vcf=args.wakhan_dir+'/'+model+'/vcf_output/'+sample+'_'+model+'_wakhan_cna_integers.vcf'
subclonal_vcf=args.wakhan_dir+'/'+model+'/vcf_output/'+sample+'_'+model+'_wakhan_cna_subclonals.vcf'

cmd="cp "+clonal_vcf+" "+sample+".selected.wakhan_cna_integers.vcf"
cmd1="cp "+subclonal_vcf+" "+sample+".selected.wakhan_cna_subclonals.vcf"

os.system(cmd)
os.system(cmd1)
