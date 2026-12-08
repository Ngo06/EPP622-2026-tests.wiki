Your Name: - Nandiny Ghosh

Server: - ISAAC_NG

Repository URL: - https://github.com/Ngo06/EPP622-2026-tests/wiki/EPP622%E2%80%902026%E2%80%90Pangenomes

## Pangenomes

Task: To evaluate whether the structure of a specific region has changed by comparing linear alignments of these genomic regions.

## Setup

```
cd /lustre/isaac24/proj/UTK0505/nghosh2/module4
mkdir test4_pangenome_data
cd test4_pangenome_data
cp /lustre/isaac24/proj/UTK0505/test4_pangenome_data/*.gff3 .
cp /lustre/isaac24/proj/UTK0505/test4_pangenome_data/*.fasta .
```

## Concatenate and index the files

```
cat *fasta > pggb_input.fasta

module load samtools
samtools faidx pggb_input.fasta
```

Generating assemblies using contrast parameters

```
conda activate apptainer

vi 03_run_pggb.sh
```

Inside the text editor

```

#!/bin/bash

#SBATCH --job-name=pggb
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=150G
#SBATCH -A ACF-UTK0011
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=3:00:00
#SBATCH -o outfiles/%x_%A.out
#SBATCH -e outfiles/%x_%A.err

eval "$(conda shell.bash hook)"
conda activate apptainer

unset -f which

cd /lustre/isaac24/proj/UTK0505/nghosh2/module4

# Percent mapping identity
P=(85 90 95)

# K-mer size
K=(51)

# Segment length
S=(1000 5000)

# Minimum block length
B=(25000)

for p in "${P[@]}"; do
    for k in "${K[@]}"; do
        for s in "${S[@]}"; do
            for b in "${B[@]}"; do

                echo "Running with parameters: -p $p, -s $s, -k $k, -l $b"

                apptainer exec -e -B "$PWD" \
                    "${PWD}/test4_pangenome_data/pggb_0.7.4--h9ee0642_0.sif" \
                    pggb \
                    -i test4_pangenome_data/pggb_input.fasta \
                    -o PGGB_OUT_p${p}_s${s}_k${k}_b${b} \
                    -n 4 \
                    -t 20 \
                    -p "$p" \
                    -s "$s" \
                    -k "$k" \
                    -l "$b" \
                    -S \
                    -m

            done
        done
    done
done

```

To run it and check if it's running

```
sbatch 03_run_pggb.sh

squeue -u nghosh2
```
After the run is done, to check I have the six .gfa files for the task

```
ls -lh PGGB_OUT*/*.final.gfa
```

Path to the task folder in which folders with the outputs are presents

```
/lustre/isaac24/proj/UTK0505/nghosh2/module4
```
Folder names of the six assemblies

```
 PGGB_OUT_p85_s1000_k51_b25000
 PGGB_OUT_p85_s5000_k51_b25000
 PGGB_OUT_p90_s1000_k51_b25000
 PGGB_OUT_p90_s5000_k51_b25000
 PGGB_OUT_p95_s1000_k51_b25000
 PGGB_OUT_p95_s5000_k51_b25000
```

Summary of the graph statistics and parameters used

| Mapping identity (%) | Segment length (bp) | Total graph length (bp) | Nodes | Edges | Paths | Steps | Connected components |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 85 | 1000 | 3243839 | 29999 | 40388 | 4 | 61764 | 1 |
| 85 | 5000 | 2919650 | 57394 | 77412 | 4 | 125884 | 1 |
| 90 | 1000 | 3242592 | 30178 | 40635 | 4 | 62278 | 1 |
| 90 | 5000 | 2933645 | 54916 | 74048 | 4 | 119917 | 1 |
| 95 | 1000 | 3327701 | 22150 | 29822 | 4 | 44219 | 2 |
| 95 | 5000 | 3056746 | 41609 | 55980 | 4 | 83646 | 2 |


## Odgi Visualization 

I am uploading the 2D viz directly. Cause, I am having trouble in minimizing the size of the graph in Bandage.

First assembly: p=85; s=1000; k=51; b=25000; 
 
<img width="1500" height="500" alt="pggb_input fasta 8fd6314 96135de 979ad90 smooth final og lay draw" src="https://github.com/user-attachments/assets/28b6b6aa-e6e8-4bce-ad4a-38eccf2808fa" />

Second assembly: p=85; s=5000; k=51; b=25000;

<img width="1500" height="500" alt="pggb_input fasta 324bf28 96135de 979ad90 smooth final og lay draw" src="https://github.com/user-attachments/assets/14c709b7-e939-4298-ad7d-52ffa3043145" />

Third assembly: p=90; s=1000; k=51; b=25000;


<img width="1500" height="500" alt="pggb_input fasta c00a24d 96135de 8088a73 smooth final og lay draw" src="https://github.com/user-attachments/assets/efd29c05-75d4-4d34-84f8-8edd07273673" />

Fourth assembly: p=90; s=5000; k=51; b=25000;

<img width="1500" height="500" alt="pggb_input fasta bf3285f 96135de 8088a73 smooth final og lay draw" src="https://github.com/user-attachments/assets/1f7eed76-a4e6-427c-9fc4-d533ebacf8f6" />

Fifth assembly: p=95; s=1000; k=51; b=25000;

<img width="1500" height="500" alt="pggb_input fasta d7e839a 96135de ef850fe smooth final og lay draw" src="https://github.com/user-attachments/assets/f9036799-4096-4beb-9e16-2ec59bd3e2ed" />

Sixth assembly: p=95; s=5000; k=51; b=25000;

<img width="1500" height="500" alt="pggb_input fasta 35d2267 96135de ef850fe smooth final og lay draw" src="https://github.com/user-attachments/assets/76178502-65f9-4b2b-b28b-4159909eca8d" />


A screenshot from Bandage of a small portion of the last assembly:


<img width="1500" height="500" alt="image" src="https://github.com/user-attachments/assets/40996bed-8c5a-409c-92b7-7e34958ae675" />

## Persephone

Indexing the genome segments

```
for f in *Ash*.fasta; do
    samtools faidx "$f"
done
```

Downloading the fasta files, the indexed files, the gff3 files to laptop

```
scp 'nghosh2@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/nghosh2/module4/test4_pangenome_data/*Ash*.fasta' .

scp 'nghosh2@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/nghosh2/module4/test4_pangenome_data/*Ash*.fasta.fai' .

scp 'nghosh2@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/nghosh2/module4/test4_pangenome_data/*.gff3' .

```







### Reflections

