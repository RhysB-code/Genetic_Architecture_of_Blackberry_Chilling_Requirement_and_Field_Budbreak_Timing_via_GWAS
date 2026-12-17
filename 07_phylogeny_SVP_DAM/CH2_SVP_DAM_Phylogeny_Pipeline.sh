#!/usr/bin/env bash
## =====================================================================
## CH2_SVP_DAM_Phylogeny_Pipeline.sh
## Gene tree of the two Ra05 candidates (Ruarg.5G342100.3, Ruarg.5G342200) with SVP/DAM relatives.
## Margaret: this can wait until after the thesis. One SVP/DAM tree + one supplementary MADS-box tree + a short description.
##
## YOU MUST SUPPLY (nothing below is guessed or invented):
##   proteomes/rubus_argutus_v1.2.faa      GDR annotation protein file (Ruarg.*)
##   proteomes/hillquist.faa               Hillquist proteome (all SVP-like proteins come from here)
##   proteomes/{peach,strawberry,apple,pear,black_raspberry}.faa   one proteome file per species
##   seeds/svp_dam_seeds.faa               reference proteins: Arabidopsis SVP (AT2G22540) plus peach DAM1-6, apple and other
##                                         SVP/DAM proteins you pick from the papers Margaret linked (Wu 2017; Bielenberg 2008; Lloret 2021)
##   seeds/mads_outgroups.faa              a few type II MADS-box proteins from other clades (e.g. SOC1, AP1) to root the MADS-box tree
## Tools (conda/HPC): hmmer, blast+, mafft, trimal, iqtree2, seqkit, samtools
## Run:  bash CH2_SVP_DAM_Phylogeny_Pipeline.sh
## =====================================================================
set -euo pipefail
THREADS=8
mkdir -p work hits aln trees

## 1. Find MADS-box proteins in every proteome (Pfam PF00319 SRF-type TF / MADS domain; K-box PF01486)
##    hmm models: download PF00319.hmm and PF01486.hmm from InterPro/Pfam and put them in hmm/
for f in proteomes/*.faa; do
  sp=$(basename "$f" .faa)
  hmmsearch --cpu $THREADS --domtblout hits/${sp}.MADS.domtbl -E 1e-5 hmm/PF00319.hmm "$f" > /dev/null
  grep -v '^#' hits/${sp}.MADS.domtbl | awk '{print $1}' | sort -u > hits/${sp}.MADS.ids
  seqkit grep -f hits/${sp}.MADS.ids "$f" | seqkit replace -p '^' -r "${sp}|" > hits/${sp}.MADS.faa
done

## 2. Keep SVP/DAM-like proteins: best BLASTp hit to the SVP/DAM seeds is an SVP/DAM seed (not SOC1/AP1/etc.)
cat seeds/svp_dam_seeds.faa seeds/mads_outgroups.faa > work/seeds_all.faa
makeblastdb -in work/seeds_all.faa -dbtype prot -out work/seeds_db > /dev/null
cat hits/*.MADS.faa > work/all_MADS.faa
blastp -query work/all_MADS.faa -db work/seeds_db -evalue 1e-10 -max_target_seqs 1 -num_threads $THREADS \
       -outfmt "6 qseqid sseqid pident length evalue bitscore" > work/best_hit_to_seeds.tsv
grep -F -f <(grep '>' seeds/svp_dam_seeds.faa | sed 's/>//; s/ .*//') work/best_hit_to_seeds.tsv | cut -f1 | sort -u > work/svp_like.ids
echo "SVP/DAM-like proteins kept: $(wc -l < work/svp_like.ids)"

## 3. Domain and gene-model check: drop fragments (MADS domain missing, or protein < 60% of the median length)
seqkit grep -f work/svp_like.ids work/all_MADS.faa > work/svp_like.faa
seqkit fx2tab -n -l work/svp_like.faa | awk '{print $NF}' | sort -n | awk '{a[NR]=$1} END{print a[int(NR/2)+1]}' > work/median_len.txt
MED=$(cat work/median_len.txt)
seqkit seq -m $(( MED * 60 / 100 )) work/svp_like.faa > work/svp_like.full.faa
echo "after length filter: $(grep -c '>' work/svp_like.full.faa)  (CHECK that Ruarg.5G342100.3 and Ruarg.5G342200 are still present)"
grep -c -E 'Ruarg.5G342100|Ruarg.5G342200' work/svp_like.full.faa || echo "WARNING: a candidate was filtered out; inspect it by hand"
cat work/svp_like.full.faa seeds/svp_dam_seeds.faa seeds/mads_outgroups.faa | seqkit rmdup -s -n > work/tree_input.faa

## 4. Align (MAFFT), trim poorly aligned columns (trimAl), then look at the alignment in a viewer before trusting it
mafft --auto --thread $THREADS --reorder work/tree_input.faa > aln/svp_dam.aln.faa
trimal -in aln/svp_dam.aln.faa -out aln/svp_dam.trim.faa -automated1

## 5. Maximum-likelihood tree: model selection (ModelFinder) + 1000 ultrafast bootstraps + SH-aLRT
iqtree2 -s aln/svp_dam.trim.faa -m MFP -B 1000 -alrt 1000 -T AUTO --prefix trees/svp_dam
##   trees/svp_dam.treefile  = the tree (support is written as SH-aLRT/UFBoot);  trees/svp_dam.iqtree = chosen model and log

## 6. Supplementary tree of ALL MADS-box proteins (same steps, larger input)
cat work/all_MADS.faa seeds/svp_dam_seeds.faa seeds/mads_outgroups.faa | seqkit rmdup -s -n > work/mads_all_input.faa
mafft --auto --thread $THREADS work/mads_all_input.faa > aln/mads_all.aln.faa
trimal -in aln/mads_all.aln.faa -out aln/mads_all.trim.faa -automated1
iqtree2 -s aln/mads_all.trim.faa -m MFP -B 1000 -alrt 1000 -T AUTO --prefix trees/mads_all

## 7. Genomic position and tandem duplication of the Rubus SVP/DAM genes
##    Needs the GDR gene GFF (Rubus argutus v1.2). Genes of the same clade <= 10 genes apart (or < 100 kb) are tandem copies.
if [ -f annotation/rubus_argutus_v1.2.gff3 ]; then
  grep -F -f <(grep '^>' work/svp_like.full.faa | sed 's/>//; s/^[^|]*|//' | grep '^Ruarg') annotation/rubus_argutus_v1.2.gff3 \
    | awk '$3=="gene"{print $1"\t"$4"\t"$5"\t"$9}' | sort -k1,1 -k2,2n > trees/rubus_svp_dam_positions.tsv
  cat trees/rubus_svp_dam_positions.tsv
fi
echo "Done. Draw the tree with CH2_SVP_DAM_Tree_Plot.R"
