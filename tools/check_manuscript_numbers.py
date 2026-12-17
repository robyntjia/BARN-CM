"""Check that the numbers in the manuscript appear in the pipeline outputs.

Usage:
    python tools/check_manuscript_numbers.py manuscript.tex BARN-CM_outputs_v3

Every decimal number and every integer above 10 in the manuscript body is
compared with all numbers in the output tables (tables/*.csv and
verification/*.csv), allowing for the rounding implied by the number of
decimals written and for percentages. Numbers that match nothing are listed
for manual review; references, citations, labels and years are skipped.
This is a screen for typing and transcription errors, not a proof that each
number is the right one: a match means only that the value occurs somewhere
in the outputs.
"""
import glob
import re
import sys

import numpy as np
import pandas as pd


def output_values(outdir):
    vals = []
    files = glob.glob(f"{outdir}/tables/*.csv") + glob.glob(f"{outdir}/verification/*.csv")
    for f in files:
        d = pd.read_csv(f, dtype=str, keep_default_na=False)
        for c in d.columns:
            for v in d[c]:
                for t in re.findall(r"-?\d+\.?\d*(?:e-?\d+)?", v):
                    try:
                        vals.append(float(t))
                    except ValueError:
                        pass
    return np.unique(np.array(vals))


def manuscript_numbers(path):
    tex = open(path, encoding="utf-8").read()
    body = tex[tex.index("\\begin{abstract}"):tex.index("\\bibliographystyle")]
    if "\\appendix" in tex:
        body += tex[tex.index("\\appendix"):]
    body = re.sub(r"\\(label|ref|eqref|citep|citet|cite|url|includegraphics(\[[^\]]*\])?)\{[^}]*\}", "", body)
    body = re.sub(r"(?<!\\)%.*", "", body)
    for m in re.finditer(r"(?<![\w\\.])(-?\d+(?:,\d{3})*(?:\.\d+)?)(?![\w])", body):
        s = m.group(1).replace(",", "")
        x = float(s)
        dec = len(s.split(".")[1]) if "." in s else 0
        if dec == 0 and (abs(x) <= 10 or 1900 < x < 2100):
            continue
        yield s, x, dec, body[max(0, m.start() - 60):m.end() + 30].replace("\n", " ")


def main(tex_path, outdir):
    vals = output_values(outdir)

    def found(x, dec):
        for c, tol in [(x, 0.5 * 10 ** -dec), (x / 100, 0.5 * 10 ** -dec / 100)]:
            if np.any(np.abs(np.abs(vals) - abs(c)) <= tol + 1e-12):
                return True
        return False

    rows = [(s, found(x, d), ctx) for s, x, d, ctx in manuscript_numbers(tex_path)]
    df = pd.DataFrame(rows, columns=["number", "found", "context"])
    miss = df[~df.found]
    print(f"{len(df)} numbers checked; {len(miss)} not found in the outputs")
    pd.set_option("display.max_colwidth", 120)
    if len(miss):
        print(miss.to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
