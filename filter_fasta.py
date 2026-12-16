#!/usr/bin/env python3
"""
PURPOSE:
Filter fasta files by removing same-species duplicate sequences and genes of
spurious length.

Duplicates are only removed within one species (species is inferred from the
gene ID, see SPECIES_PATTERNS). Within a species, the script removes:
  - repeated gene IDs (first copy kept)
  - identical sequences (first gene kept)
  - partial duplicates: sequences contained in a longer sequence (longest kept)
Sequences are compared ignoring case, whitespace and a trailing stop '*'.
After duplicates are removed, genes are filtered by length.

INPUT (one of):
	-fasta <file>        one fasta file
	-dir <directory>     all files ending in .fa or .fasta in this directory

OPTIONAL:
	-bp <int>            remove genes shorter than this length (no upper cutoff)
	-stdv <number>       remove genes more than this many standard deviations
	                     shorter or longer than the mean length (default 3).
	                     Used when -bp is not given.
	-save <file>         output file name (only with -fasta)
	-species-map <tsv>   extra species rules: <python regex on gene ID><TAB><species>,
	                     one per line ('#' comments allowed). Checked before the
	                     built-in rules, so they can add or override species.
	-list-species        print how each gene ID was assigned to a species, then exit.
	                     Use this to check the grouping before filtering.

OUTPUT:
	<fasta>_filter.fa           filtered fasta (written to the current directory)
	filtered_count_matrix.txt   post-filter gene count per species for each fasta
	filter_report.tsv           every removed gene and why
"""
import os
import re
import statistics
import sys
import time
from collections import defaultdict

# (regex on gene ID, species label). Order matters: first match wins.
SPECIES_PATTERNS = [
    (r"^Emon_", "Ensete_ventricosum"),          # augustus/maker/snap = same species
    (r"^Pavir\.", "Panicum_virgatum"),
    (r"^Seita\.", "Setaria_italica"),
    (r"^Sevir\.", "Setaria_viridis"),
    (r"^Sobic\.", "Sorghum_bicolor"),
    (r"^GSMUA_", "Musa_acuminata"),
    (r"^Bradi", "Brachypodium_distachyon"),
    (r"^Brast", "Brachypodium_stacei"),
    (r"^Brasy", "Brachypodium_sylvaticum"),
    (r"^LOC_Os", "Oryza_sativa"),
    (r"^Zm", "Zea_mays"),
    (r"^Zosma", "Zostera_marina"),
    (r"^Spipo", "Spirodela_polyrhiza"),
    (r"^Aco\d", "Ananas_comosus"),
    (r"^Acamev", "Acamev"),
    (r"^evm_\d+\.model\.AmTr", "Amborella_trichopoda"),
    (r"^p\d+\.\d+_sc", "p5_sc"),
    (r"^AH\d", "Amaranthus_hypochondriacus"),
    (r"^AT[1-5CM]G\d", "Arabidopsis_thaliana"),
    (r"^Aoff_", "Asparagus_officinalis"),
    (r"^Apos_", "Apostasia_shenzhenica"),
    (r"^Aqcoe", "Aquilegia_coerulea"),
    (r"^Azfi_", "Azolla_filiculoides"),
    (r"^Bol\d", "Brassica_oleracea"),
    (r"^Brara\.", "Brassica_rapa"),
    (r"^Cucsa\.", "Cucumis_sativus"),
    (r"^DCAR_", "Daucus_carota"),
    (r"^Dcat_", "Dendrobium_catenatum"),
    (r"^Eucgr\.", "Eucalyptus_grandis"),
    (r"^Gorai\.", "Gossypium_raimondii"),
    (r"^Kaladp", "Kalanchoe_fedtschenkoi"),
    (r"^MA_\d", "Picea_abies"),
    (r"^Mapoly", "Marchantia_polymorpha"),
    (r"^Medtr", "Medicago_truncatula"),
    (r"^Migut\.", "Mimulus_guttatus"),
    (r"^Oropetium_", "Oropetium_thomaeum"),
    (r"^PGSC\d", "Solanum_tuberosum"),
    (r"^Pequ_", "Phalaenopsis_equestris"),
    (r"^PhHAL\.", "Panicum_hallii"),
    (r"^Phvul\.", "Phaseolus_vulgaris"),
    (r"^Potri\.", "Populus_trichocarpa"),
    (r"^Pp3c", "Physcomitrium_patens"),
    (r"^Sacu_", "Salvinia_cucullata"),
    (r"^Sphfalx", "Sphagnum_fallax"),
    (r"^Thecc", "Theobroma_cacao"),
    (r"^gene\d+-v\d", "Fragaria_vesca"),          # v1.0 and v2.0.a2 hybrid = same species
    (r"^\d+\.m\d+", "Ricinus_communis"),          # TIGR castor bean IDs, e.g. 29568.m000289
    (r"^B[A-Z]{2}\d+\.\d+_CoLAC", "Coffea_GenBank_CoLAC"),
    (r"^[XN]P_\d", "RefSeq_unspecified"),          # species not encoded in RefSeq accession
    (r"^\d+$", "numeric_id_unspecified"),          # bare numeric IDs (e.g. JGI protein IDs)
]

FALLBACK_TAG = " [fallback]"


def usage(msg=None):
    if msg:
        print("ERROR:", msg, file=sys.stderr)
    sys.exit(__doc__)


def parse_args(argv):
    opts = {"dir": None, "fasta": None, "bp": None, "stdv": 3.0, "save": None,
            "species_map": None, "list_species": False}
    i = 0
    while i < len(argv):
        a = argv[i]
        if a == "-list-species":
            opts["list_species"] = True
            i += 1
            continue
        if a not in ("-dir", "-fasta", "-bp", "-stdv", "-save", "-species-map"):
            usage("unknown option %s" % a)
        if i + 1 >= len(argv):
            usage("%s needs a value" % a)
        val = argv[i + 1]
        if a == "-bp":
            opts["bp"] = int(val)
        elif a == "-stdv":
            opts["stdv"] = float(val)
        else:
            opts[a.lstrip("-").replace("-", "_")] = val
        i += 2
    if bool(opts["dir"]) == bool(opts["fasta"]):
        usage("give exactly one of -fasta or -dir")
    if opts["save"] and opts["dir"]:
        usage("-save only works with -fasta")
    return opts


def clean_id(gene):
    """Remove characters from gene IDs that break Newick trees and downstream tools."""
    gene = re.sub(r'["():,=]', "", gene.strip())
    return re.sub(r"\s+", "_", gene)


def load_species_map(path):
    rules = []
    with open(path) as f:
        for n, line in enumerate(f, 1):
            line = line.rstrip("\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                sys.exit("%s:%d: expected '<regex><TAB><species>'" % (path, n))
            rules.append((parts[0], parts[1].strip()))
    return rules


def species_of(gene, extra_rules):
    """Return (species label, True if an explicit rule matched)."""
    for pat, sp in extra_rules + SPECIES_PATTERNS:
        if re.match(pat, gene):
            return sp, True
    for pat in (r"^([A-Za-z]+_[A-Za-z]+_v)",   # e.g. Hor_Vul_v, Allium_Sat_v
                r"^([A-Za-z]+_[A-Za-z]+_)",    # e.g. CALSI_Maker
                r"^([A-Za-z]+)",               # e.g. Joascv, STRANG
                r"^([^\W_]+)"):                # anything else: leading alnum token
        m = re.match(pat, gene)
        if m:
            return m.group(1), False
    return "UNKNOWN", False


def read_fasta(path):
    """Return list of (gene ID, sequence). Gene ID is the header up to the first whitespace."""
    recs, gene, seq = [], None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if gene is not None:
                    recs.append((gene, "".join(seq)))
                header = line[1:].split()
                gene, seq = clean_id(header[0] if header else ""), []
            elif line:
                seq.append(line)
    if gene is not None:
        recs.append((gene, "".join(seq)))
    return recs


def norm(seq):
    return re.sub(r"\s", "", seq).upper().rstrip("*")


def remove_dups(recs, extra_rules):
    """Remove same-species duplicates.

    Returns (kept records in input order, [(gene, species, reason, kept_gene)]).
    """
    removed, seen_ids, firsts = [], set(), []
    by_species = defaultdict(list)
    for gene, seq in recs:
        sp = species_of(gene, extra_rules)[0]
        if gene in seen_ids:
            removed.append((gene, sp, "duplicate_id", gene))
            continue
        seen_ids.add(gene)
        firsts.append((gene, seq))
        by_species[sp].append((gene, norm(seq)))

    keep_ids = set()
    for sp, genes in by_species.items():
        # longest first (stable, so ties keep input order): each sequence only
        # needs comparing against the ones already kept
        kept = []  # (gene, normalized seq)
        for gene, n in sorted(genes, key=lambda g: -len(g[1])):
            match = next(((k, kn) for k, kn in kept if n in kn), None)
            if match is None:
                kept.append((gene, n))
                keep_ids.add(gene)
            else:
                reason = "identical_sequence" if n == match[1] else "partial_duplicate"
                removed.append((gene, sp, reason, match[0]))
    return [(g, s) for g, s in firsts if g in keep_ids], removed


def length_cutoffs(recs, z):
    """Cutoffs at mean -/+ z*stdev of sequence length. Lower cutoff is None if it would be negative."""
    lengths = [len(s) for _, s in recs]
    if len(lengths) < 2:
        return None, None
    sd = statistics.stdev(lengths)
    mn = statistics.mean(lengths)
    print("stdev of gene lengths: ", sd)
    print("mean of gene lengths: ", mn)
    lo, hi = mn - z * sd, mn + z * sd
    if lo < 0:
        print("z*stdev is greater than mean. Trying mean-stdev only.")
        lo = mn - sd
        if lo < 0:
            print("stdev is greater than mean, try giving -bp cutoff")
            lo = None
    print("cutoff mean-/+z*std: ", lo, hi)
    return lo, hi


def filter_file(path, save, opts, extra_rules, report):
    """Filter one fasta. Returns {species: number of genes kept}."""
    recs = read_fasta(path)
    print("number of genes in fasta:", len(recs))
    # cutoffs are computed on all genes, before duplicates are removed
    if opts["bp"] is None:
        lo, hi = length_cutoffs(recs, opts["stdv"])
    else:
        lo, hi = opts["bp"], None

    recs, removed = remove_dups(recs, extra_rules)
    print("number of genes in fasta after dups removed:", len(recs))
    for gene, sp, reason, kept in removed:
        print("%s removed (%s of %s)" % (gene, reason, kept))
        report.append((path, sp, gene, reason, kept))

    counts = defaultdict(int)
    with open(save, "w") as out:
        for gene, seq in recs:
            sp = species_of(gene, extra_rules)[0]
            if lo is not None and len(seq) < lo:
                print(gene, " removed because too short, less than ", lo)
                report.append((path, sp, gene, "too_short", ""))
            elif hi is not None and len(seq) > hi:
                print(gene, " removed because too long, more than ", hi)
                report.append((path, sp, gene, "too_long", ""))
            else:
                out.write(">%s\n%s\n" % (gene, seq))
                counts[sp] += 1
    return counts


def list_species(files, extra_rules):
    groups = defaultdict(list)
    for path in files:
        for gene, _ in read_fasta(path):
            sp, explicit = species_of(gene, extra_rules)
            groups[sp + ("" if explicit else FALLBACK_TAG)].append(gene)
    print("species\tn_seqs\texample_ids")
    for sp in sorted(groups, key=str.lower):
        print("%s\t%d\t%s" % (sp, len(groups[sp]), ", ".join(groups[sp][:3])))
    n_fb = sum(len(v) for k, v in groups.items() if k.endswith(FALLBACK_TAG))
    if n_fb:
        print("\n%d gene IDs matched only a generic fallback rule%s; add rules with "
              "-species-map if the grouping is wrong." % (n_fb, FALLBACK_TAG), file=sys.stderr)


def main(argv):
    start = time.time()
    opts = parse_args(argv)
    extra_rules = load_species_map(opts["species_map"]) if opts["species_map"] else []

    if opts["dir"]:
        files = [os.path.join(opts["dir"], f) for f in sorted(os.listdir(opts["dir"]))
                 if f.endswith((".fa", ".fasta"))]
    else:
        files = [opts["fasta"]]

    if opts["list_species"]:
        list_species(files, extra_rules)
        return

    report = []
    all_counts = {}  # file name -> {species: count}
    for path in files:
        name = os.path.basename(path)
        print(name)
        save = opts["save"] or name + "_filter.fa"
        all_counts[name] = filter_file(path, save, opts, extra_rules, report)

    # gene count per species for each file
    species = sorted({sp for c in all_counts.values() for sp in c}, key=str.lower)
    with open("filtered_count_matrix.txt", "w") as out:
        out.write("file\t%s\n" % "\t".join(species))
        for name, c in all_counts.items():
            out.write("%s\t%s\n" % (name, "\t".join(str(c.get(sp, 0)) for sp in species)))

    with open("filter_report.tsv", "w") as out:
        out.write("file\tspecies\tremoved_id\treason\tkept_id\n")
        for row in report:
            out.write("\t".join(row) + "\n")

    print("Run time: %.2f min" % ((time.time() - start) / 60))


if __name__ == "__main__":
    main(sys.argv[1:])
