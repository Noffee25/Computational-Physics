"""Check every quote in cp1_facts.json against a plain-text rendering of its source.

usage: python verify_cp1_quotes.py <cp1_facts.json> <source_tag>=<text_file> [<source_tag>=<text_file> ...]

Each quote is split at '...' into fragments; each fragment is normalised (lower case,
unicode math/quotes folded, non-alphanumerics dropped) and searched for as a substring of
the normalised source text.  For fragments that are not found, the longest word-prefix
that *is* found is reported with surrounding context so the mismatch can be inspected.
"""
import json
import re
import sys
import unicodedata

FOLD = {
    "’": "'", "‘": "'", "“": '"', "”": '"', "–": "-", "—": "-", "−": "-",
    "×": "x", "∇": "nabla", "²": "2", "⁻": "-", "⁶": "6", "⁴": "4", "³": "3",
    "√": "sqrt", "λ": "lambda", "σ": "sigma", "≈": "~", "∼": "~", "°": " deg",
    "ﬁ": "fi", "ﬂ": "fl", "½": "1/2", "¼": "1/4", "⅛": "1/8", "¾": "3/4",
}


def norm(s):
    s = "".join(FOLD.get(c, c) for c in s)
    s = unicodedata.normalize("NFKD", s)
    s = s.lower()
    s = re.sub(r"-\s*\n\s*", "", s)          # de-hyphenate line breaks
    s = re.sub(r"[^a-z0-9]+", " ", s)
    return " ".join(s.split())


def main():
    facts = json.load(open(sys.argv[1], encoding="utf-8"))["facts"]
    texts = {}
    for arg in sys.argv[2:]:
        tag, path = arg.split("=", 1)
        texts.setdefault(tag, "")
        texts[tag] += " " + norm(open(path, encoding="utf-8", errors="replace").read())
    n_ok = n_bad = n_skip = 0
    for i, f in enumerate(facts):
        q = f.get("quote")
        if not q:
            continue
        src = f["source"]
        if src not in texts:
            n_skip += 1
            continue
        ref = texts[src]
        frags = [x for x in re.split(r"\.\.\.|…", q) if norm(x)]
        bad = []
        for fr in frags:
            nf = norm(fr)
            if nf in ref:
                continue
            words = nf.split()
            lo, best = 0, 0
            for k in range(len(words), 0, -1):
                if " ".join(words[:k]) in ref:
                    best = k
                    break
            pos = ref.find(" ".join(words[:best])) if best else -1
            ctx = ref[pos:pos + len(nf) + 80] if pos >= 0 else ""
            bad.append((fr.strip(), best, len(words), ctx))
        if bad:
            n_bad += 1
            print(f"[{i}] {f['quantity']}  ({f['locator']})")
            for fr, best, nw, ctx in bad:
                print(f"    FRAG ({best}/{nw} words matched): {fr[:300]}")
                print(f"    REF : {ctx[:400]}")
        else:
            n_ok += 1
    print(f"quotes verified: {n_ok}; with unmatched fragments: {n_bad}; source not checked: {n_skip}")


if __name__ == "__main__":
    main()
