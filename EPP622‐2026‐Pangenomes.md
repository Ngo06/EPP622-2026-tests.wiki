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

After loading into Persephone and aligning them using Minimap2:

Structural variant 1: Potential large inversion

Comparing Oregon ash_Chr08 and White ash_Chr17.

A large red, hourglass-shaped alignment ribbon was observed between approximately 200–600 kb in Oregon ash and 430–800 kb in White ash.
The crossed alignment indicates that the homologous sequences are aligned in opposite orientations. This suggests a potential large inversion or reverse-oriented genomic rearrangement. I think, the homologous sequences are located on different chromosomes in the two species, which is consistent with the movement of the sex-determining region during ash genome evolution.

<img width="1500" height="500" alt="image" src="https://github.com/user-attachments/assets/e26cdbb7-f75f-4cb4-82ef-96062987e0b2" />

Structural variant 2: Potential translocation or genomic rearrangement

The Minimap2 alignment between White ash_Chr17) and Carolina ash_Chr15) showed several crossing alignment ribbons connecting different genomic positions. A group of blue ribbons connects approximately 100–170 kb in White ash to 620–710 kb in Carolina ash. Although these sequences align in the same orientation, their relative positions differ substantially between the two species. This suggests a potential rearrangement of homologous genomic regions. The presence of homologous sequences on different chromosomes is also consistent with the movement of the sex-determining region during ash genome evolution.


<img width="1500" height="1000" alt="image" src="https://github.com/user-attachments/assets/7c356f00-f1f4-416f-856c-7623dd88cfc9" />

Structural variant 3: The alignment between Carolina ash_Chr15) and Oregon ash_Chr08), I observed multiple red ribbons originating from approximately 90–100 kb in Carolina ash and connecting to different genomic positions in Oregon ash.
This one-to-many alignment pattern suggests that a DNA sequence present in Carolina ash may have multiple homologous copies in Oregon ash.
Therefore, I interpret this as a potential duplication. However, the presence of repetitive sequences or transposable elements could also explain this alignment pattern.


<img width="1500" height="500" alt="image" src="https://github.com/user-attachments/assets/7afea723-9cfe-4db7-a169-0c6715857459" />



### Reflections

In the 2D Odgi-viz, The 2D ODGI visualization shows an elongated graph structure with several branching regions and bubble-like structures.
Some regions appear relatively linear, while others contain multiple alternative connections, suggesting differences in DNA sequences among the four ash species. The 1D ODGI visualization shows both shared and non-shared regions among the four genomic sequences. Long connections between distant graph positions suggest possible genomic rearrangements. At 85% and 90% mapping identity, all nodes belong to a single connected component. However, at 95% mapping identity, the graphs contain two connected components, including one isolated node.

Increasing the segment length from 1000 bp to 5000 bp consistently decreased the total graph length at all three mapping identities. In contrast, increasing the segment length substantially increased the number of nodes and edges. The graph generated using P = 85% and S = 5,000 bp contained the highest number of nodes (57,394) and edges (77,412), but the lowest total graph length (2,919,650 bp). The graph generated using P = 95% and S = 1,000 bp contained the lowest number of nodes (22,150) and edges (29,822), but the highest total graph length (3,327,701 bp). Increasing mapping identity from 90% to 95% reduced the number of nodes and edges at both segment lengths. Increasing segment length reduced the average node length, indicating that the genomic sequences were divided into a larger number of smaller DNA segments.

I noticed that a graph with more nodes and edges does not necessarily contain more genetic information. For example, the assembly generated using P = 85 and S = 5000 bp contained more than twice as many nodes and edges as the assembly generated using P = 95 and S = 1000 bp. However, all six assemblies contained four genome paths with the same combined sequence length of 4606004 bp. A smaller total graph length may indicate that more homologous DNA sequences are collapsed into shared nodes rather than represented separately. Lower mapping stringency may increase the sharing of sequences but could also introduce ambiguous connections between repetitive or divergent regions. Higher mapping stringency may produce fewer nodes and edges while retaining more divergent sequences separately.

Overall, I realized that graph complexity depends not only on biological variation but also on the computational parameters used during graph construction. Therefore, in my opinion, the most complex graph is not necessarily the most biologically accurate or informative graph.

Before conducting this analysis, I thought that incorporating multiple genomes into a pangenome would largely solve the problem of reference bias. However, after performing the parameter sweeps using PGGB, I realized that pangenomes can reduce reference bias but cannot completely eliminate it. The selection of input genomes and computational parameters can significantly influence the resulting graph structure. In my analysis, increasing the segment length from 1,000 bp to 5,000 bp reduced the total graph length but substantially increased the number of nodes and edges. Additionally, increasing mapping identity to 95% resulted in two connected components instead of one. These observations demonstrate that the same input sequences can produce different graph structures depending on the selected parameters. Complex structural variations, such as translocations between chromosomes, make pangenome construction and interpretation more challenging. In the Persephone analysis, I observed homologous regions located on different chromosomes among the ash species. Although a pangenome can represent these relationships, distinguishing actual biological rearrangements from repetitive sequences or ambiguous alignments remains challenging. Therefore, pangenomes are valuable for reducing reference bias, but their accuracy depends on input genome quality, parameter selection and appropriate biological interpretation.

A confusing part for me is how to determine which reference genomes should be included in a pangenome. If the selected genomes do not adequately represent the genetic diversity of a species, the resulting pangenome may still be biased toward certain populations or genotypes. Also the graph based pangenomes, after 2D visualization made me confused about why this needs to be this complexly presented. I am also confused on if different parameters can create quite different graphs, how do I select the most usable one to answer biological questions.

I think using a single reference genome can result in missing important genetic variations while using for my work like- finding soybean resistance to nematodes, particularly when resistant genotypes contain sequences that are absent from the reference genome. A soybean pangenome incorporating both resistant and susceptible genotypes could help identify presence–absence variations, copy number variations, insertions, deletions and other structural variations associated with nematode resistance. It could also support QTL mapping and candidate gene identification by providing a more comprehensive representation of genomic variation within resistance-associated regions. However, the computational requirements and complexity of interpreting pangenome graphs would need to be considered.

My understanding of pangenomes was mainly conceptual before this class. I understood that a pangenome represented genetic information from multiple individuals or genotypes rather than relying on a single reference genome. However, I was not familiar with how graph-based pangenomes were constructed, visualized or analyzed. Through this assignment I got to know about graph based pangenomes, their usefulness, also the limitations and things to work on before using them for actual scientific research. 

I also find it challenging to distinguish graph complexity caused by genuine structural variation from complexity caused by repetitive sequences or ambiguous alignments. The visualization of large graphs is another technical challenge, as I experienced difficulties displaying the entire graph in Bandage.

The choice between haplotype-resolved and primary genome assemblies can significantly influence pangenome construction. Using haplotype-resolved assemblies allows a pangenome to capture genetic variation between individuals as well as variation between the two haplotypes within an individual. In contrast, primary assemblies may exclude alternative alleles or collapse differences between haplotypes, potentially resulting in an incomplete representation of genetic diversity. 

All over it was great to start learning about pangenomes which is a growing field of bioinformatics.

