import gzip, json, collections, re, sys

VER = re.compile(r"\.\d+$")
def base(gid): return VER.sub("", gid)

def load(path):
    genes, tx, n = {}, {}, 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line[0] == "#": continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9: continue
            n += 1
            feat = p[2]
            if feat not in ("gene", "transcript", "exon"): continue
            a = {}
            for kv in p[8].split(";"):
                kv = kv.strip()
                if kv:
                    k, _, v = kv.partition(" ")
                    a[k] = v.strip('"')
            gid = a.get("gene_id")
            if not gid: continue
            b = base(gid)
            if feat == "gene":
                genes[b] = {"full": gid, "name": a.get("gene_name"), "chr": p[0], "start": int(p[3]),
                            "end": int(p[4]), "strand": p[6], "type": a.get("gene_type"), "tx": 0, "exons": 0}
            elif feat == "transcript":
                if b in genes: genes[b]["tx"] += 1
                tid = a.get("transcript_id")
                if tid: tx[base(tid)] = {"gene": b, "start": int(p[3]), "end": int(p[4]), "exons": 0}
            elif feat == "exon":
                if b in genes: genes[b]["exons"] += 1
                tid = a.get("transcript_id")
                if tid and base(tid) in tx: tx[base(tid)]["exons"] += 1
    return genes, tx, n

def classify_move(x, y):
    ds, de = y["start"] - x["start"], y["end"] - x["end"]
    lx, ly = x["end"] - x["start"] + 1, y["end"] - y["start"] + 1
    if ds == de: return "shifted"
    if ds <= 0 and de >= 0: return "extended"
    if ds >= 0 and de <= 0: return "trimmed"
    return "reshaped"

def run(fa, fb):
    A, AT, NA = load(fa); B, BT, NB = load(fb)
    ka, kb = set(A), set(B)
    only_a, only_b, both = ka - kb, kb - ka, ka & kb
    # naive (full-ID) comparison for contrast
    fa_ids = {A[g]["full"] for g in A}; fb_ids = {B[g]["full"] for g in B}
    naive_retired = len(fa_ids - fb_ids); naive_added = len(fb_ids - fa_ids)
    version_bumped = sum(1 for g in both if A[g]["full"] != B[g]["full"])
    moved, same, renames, typechg = [], 0, [], []
    for g in both:
        x, y = A[g], B[g]
        if x["start"] != y["start"] or x["end"] != y["end"]:
            moved.append({"id": g, "name": y["name"] or x["name"], "chr": x["chr"], "kind": classify_move(x, y),
                          "old": [x["start"], x["end"]], "new": [y["start"], y["end"]],
                          "d_start": y["start"] - x["start"], "d_end": y["end"] - x["end"]})
        else:
            same += 1
        if (x["name"] or "") != (y["name"] or ""):
            renames.append({"id": g, "old": x["name"], "new": y["name"], "type": y["type"], "chr": x["chr"]})
        if x["type"] != y["type"]:
            typechg.append({"id": g, "name": y["name"] or x["name"], "old": x["type"], "new": y["type"]})
    # merges: a retired gene whose span is mostly covered by an added gene
    by_chr = collections.defaultdict(list)
    for g in only_b: by_chr[B[g]["chr"]].append(g)
    merges = []
    for g in only_a:
        x = A[g]; L = x["end"] - x["start"] + 1
        best = None
        for h in by_chr.get(x["chr"], []):
            o = max(0, min(x["end"], B[h]["end"]) - max(x["start"], B[h]["start"]) + 1)
            if o >= 0.5 * L and (best is None or o > best[1]): best = (h, o)
        if best:
            y = B[best[0]]
            merges.append({"retired": g, "retired_name": x["name"], "retired_type": x["type"],
                           "added": best[0], "added_name": y["name"], "added_type": y["type"],
                           "chr": x["chr"], "overlap_frac": round(best[1] / L, 3)})
    def biotypes(D, keys): 
        c = collections.Counter(D[k]["type"] or "?" for k in keys); return c.most_common(12)
    out = {
      "files": {"a": fa, "b": fb}, "lines": [NA, NB],
      "genes_a": len(A), "genes_b": len(B), "tx_a": len(AT), "tx_b": len(BT),
      "naive": {"retired": naive_retired, "added": naive_added},
      "version_bumped": version_bumped,
      "retired": len(only_a), "added": len(only_b),
      "identical": same, "moved": len(moved), "renamed": len(renames), "biotype_changed": len(typechg),
      "merges": len(merges),
      "tx_retired": len(set(AT) - set(BT)), "tx_added": len(set(BT) - set(AT)),
      "retired_by_type": biotypes(A, only_a), "added_by_type": biotypes(B, only_b),
      "moved_examples": sorted(moved, key=lambda m: -(abs(m["d_start"]) + abs(m["d_end"])))[:12],
      "renames": sorted(renames, key=lambda r: (r["type"] or "", r["id"]))[:40],
      "biotype_changes": typechg[:20],
      "merge_examples": sorted(merges, key=lambda m: -m["overlap_frac"])[:12],
    }
    return out

if __name__ == "__main__":
    out = run(sys.argv[1], sys.argv[2])
    json.dump(out, open("drift.json", "w"), indent=1)
    for k in ["genes_a","genes_b","tx_a","tx_b","naive","version_bumped","retired","added","identical","moved","renamed","biotype_changed","merges","tx_retired","tx_added"]:
        print(k, out[k])
    print("retired_by_type", out["retired_by_type"][:6])
    print("added_by_type", out["added_by_type"][:6])
    print("renames sample", [(r["old"], r["new"]) for r in out["renames"][:8]])
    print("merges sample", [(m["retired_name"] or m["retired"], m["added_name"] or m["added"], m["overlap_frac"]) for m in out["merge_examples"][:6]])
