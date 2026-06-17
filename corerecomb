#!/usr/bin/env bash

set -eo pipefail

# --- Default Arguments ---
GENE_AL_DIR="core_gene_alignments"
PAN_FA="pan_genome_reference.fa"
EXCLUDE=""
EXTENSION="fas"
OUTFILE="corecomb.xmfa"

# --- Helper function for usage ---
usage() {
    echo "Usage: $0 [OPTIONS]"
    echo "Options:"
    echo "  --gene_al_dir STR  Path to alignment directory [$GENE_AL_DIR]"
    echo "  --pan_fa STR       Path to pan_genome_reference.fa [$PAN_FA]"
    echo "  --exclude STR      Name of genome to exclude [None]"
    echo "  --extension STR    File extension of alignments [$EXTENSION]"
    echo "  --outfile STR      Path to output XMFA file [$OUTFILE]"
    exit 1
}

# --- Parse Arguments ---
while [[ $# -gt 0 ]]; do
    case "$1" in
        --gene_al_dir) GENE_AL_DIR="$2"; shift 2 ;;
        --pan_fa)      PAN_FA="$2"; shift 2 ;;
        --exclude)     EXCLUDE="$2"; shift 2 ;;
        --extension)   EXTENSION="$2"; shift 2 ;;
        --outfile)     OUTFILE="$2"; shift 2 ;;
        --help|-h)     usage ;;
        *)             echo "Unknown option: $1"; usage ;;
    esac
done

# --- Log Progress ---
log() { echo "INFO: $(date '+%Y-%m-%d %H:%M:%S') - $1" >&2; }
warn() { echo "WARNING: $(date '+%Y-%m-%d %H:%M:%S') - $1" >&2; }
export -f warn

# --- Check Prerequisites ---
if [[ ! -f "$PAN_FA" ]]; then
    echo "Error: Reference file '$PAN_FA' not found." >&2
    exit 1
fi

log "Reading gene order from $PAN_FA"
GENE_ORDER_FILE=$(mktemp)
awk '/^>/ {sub(/^>/, ""); print $1}' "$PAN_FA" > "$GENE_ORDER_FILE"

log "Reading gene alignments from $GENE_AL_DIR *.$EXTENSION files"
GENOMES_FILE=$(mktemp)
ALIGNMENTS_DATA=$(mktemp)

for file in "$GENE_AL_DIR"/*."$EXTENSION"; do
    [[ -e "$file" ]] || continue
    gene_base=$(basename "$file" | cut -d. -f1)
    
    # Linearize multi-line FASTAs into a single line per record
    awk -v gname="$gene_base" '/^>/ {
        if (seq) { print gname "\t" id "\t" seq }
        sub(/^>/, ""); split($1, a, ";"); id=a[1]; seq=""
        next
    }
    { seq=seq $0 }
    END { if (seq) { print gname "\t" id "\t" seq } }' "$file" >> "$ALIGNMENTS_DATA"
done

# Extract unique, sorted genome list (excluding target genome)
awk -v excl="$EXCLUDE" 'BEGIN{FS="\t"} {if ($2 != excl) print $2}' "$ALIGNMENTS_DATA" | sort -u > "$GENOMES_FILE"

if [[ -n "$EXCLUDE" ]]; then
    log "Excluding genome $EXCLUDE"
fi

log "Writing XMFA file to $OUTFILE"

# --- Main Engine ---
awk -v excl="$EXCLUDE" -v gen_order_f="$GENE_ORDER_FILE" -v gen_list_f="$GENOMES_FILE" '
BEGIN {
    FS = "\t"
    
    # 1. Load the ordered genes
    gene_count = 0
    while ((getline < gen_order_f) > 0) {
        gene_order[++gene_count] = $1
    }
    close(gen_order_f)

    # 2. Load the sorted genome list
    genome_count = 0
    while ((getline < gen_list_f) > 0) {
        genomes[++genome_count] = $1
    }
    close(gen_list_f)
    
    global_offset = 0
}

# 3. Store alignment stream into memory
{
    g_name = $1
    rec_name = $2
    sequence = $3
    
    if (rec_name == excl) next
    
    # Python replace_ambiguous matching logic
    upper_seq = toupper(sequence)
    gsub(/[^ATCGN-]/, "N", upper_seq)
    
    seqdict[g_name, rec_name] = upper_seq
    
    # Enforce: gene_aln_len tracker matches Python's sequential assignment logic
    gene_aln_len[g_name] = length(upper_seq)
}

END {
    # 4. Process files based on Panaroo reference gene order
    for (m = 1; m <= gene_count; m++) {
        gene = gene_order[m]
        
        # Check if the gene directory contains an alignment file for this gene
        if (!(gene in gene_aln_len)) {
            continue
        }
        
        print "# " gene
        curr_len = gene_aln_len[gene]
        
        for (n = 1; n <= genome_count; n++) {
            genome = genomes[n]
            
            if ((gene, genome) in seqdict) {
                print ">" genome ":" global_offset "-" (global_offset + curr_len)
                print_wrapped(seqdict[gene, genome], 60)
            } else {
                # Triggers external warning hook identical to your python app logging
                cmd = sprintf("warn \"Genome %s is missing gene %s\"", genome, gene)
                system(cmd)
                
                print ">" genome
                print_wrapped(make_dashes(curr_len), 60)
            }
        }
        # Safely increment offsets across gaps
        global_offset += curr_len
        print "="
    }
}

function print_wrapped(str, width,    len, pos) {
    len = length(str)
    for (pos = 1; pos <= len; pos += width) {
        print substr(str, pos, width)
    }
}

function make_dashes(n,    s, j) {
    s = ""
    for (j = 1; j <= n; j++) s = s "-"
    return s
}' "$ALIGNMENTS_DATA" > "$OUTFILE"

# Clean up
rm -f "$GENE_ORDER_FILE" "$GENOMES_FILE" "$ALIGNMENTS_DATA"
