THIS PAGE IS BEING EDITED - IT IS NOT COMPLETE!
PLEASE COME BACK LATER.

Method for processing a large set of RNA-seq libraries to produce a common "best set".   The series of commands described below is quite long, but goes all the way from the initial Trinity assembly through final TSA submission.
It is from the AAAREADME.TXT file in the transcriptome_tools subdirectory of lemonade assemble.

```
#external software  references:
#   https://sourceforge.net/projects/lemonade-assemble/
#      for a tar.gz including most of the needed pieces.
#
#   (next is for "extract", a small utility used below)
#   https://sourceforge.net/projects/drmtools/
#   (programs from elsewhere, versions used are indicated)
#   NCBI toolbox+ (ncbi-blast-2.7.1+-1.x86_64)
#   Hmmer  3.1b1
#   Trinity 2.8.3
#   TransDecoder v5.3.0
#   InterProscan 5.30-69.0 
#   cdhit-2017_10_18
#   jellyfish 2.2.6
#   bowtie2 2.3.4.2
#CDHIT_PATH is to cdhit directory 
```  