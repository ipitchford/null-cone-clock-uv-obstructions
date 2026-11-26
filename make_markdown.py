"""Builds uv-obstructions.md from uv-obstructions.tex with pandoc, then restores what the
conversion loses: title and abstract, theorem and equation numbers, section numbers,
reader boxes, figures and table captions.  Requires uv-obstructions.aux (run pdflatex first)."""
import re, subprocess
tex = open("uv-obstructions.tex", encoding="utf8").read()
lab = dict(re.findall(r"\\newlabel\{([^}]*)\}\{\{([^}]*)\}", open("uv-obstructions.aux", encoding="utf8").read()))

def pandoc(src):
    return subprocess.run(["pandoc", "-f", "latex", "-t", "gfm", "--wrap=none"], input=src, capture_output=True, text=True, check=True).stdout

def cut(s, a, b):
    i = s.index(a); j = s.index(b, i) + len(b); return s[:i], s[i:j], s[j:]

t = tex
t = re.sub(r"\\newcommand\{\\readerbox\}\[1\]\{.*?\n", r"\\newcommand{\\readerbox}[1]{\\begin{quote}#1\\end{quote}}\n", t, count=1)
# Figure 1 (TikZ) -> text
pre, fig, post = cut(t, "\\begin{figure}[h!]\\centering\n\\begin{tikzpicture}", "\\end{figure}")
cap = re.search(r"\\caption\{(.*)\}\\label\{fig:deps\}", fig, re.S).group(1)
t = pre + ("\\begin{quote}\\S\\ref{sec:model} (model) is used in \\S\\ref{sec:kernels} (kernel estimates) and in Theorems A, B, E, F and G. "
           "\\S\\ref{sec:kernels} is used in Theorems B, C and D. Theorem A is used in Theorem B. Theorems A and B are used in \\S\\ref{sec:nonlinear}. "
           "Theorems A to G are used in \\S\\ref{sec:source}.\\end{quote}\n\n"
           "\\textbf{Figure 1.} " + cap + "\n\n") + post
# Figure 2 -> image + caption paragraph
pre, fig, post = cut(t, "\\begin{figure}[t]\\centering\n\\includegraphics", "\\end{figure}")
cap = re.search(r"\\caption\{(.*)\}\\label\{fig:main\}", fig, re.S).group(1)
t = pre + "FIGURETWOPLACEHOLDER\n\n\\textbf{Figure 2.} " + cap + "\n\n" + post
# tables: drop the float, keep the tabular, turn the caption into a paragraph
def table(m):
    body = m.group(1); c = re.search(r"\\caption\{(.*?)\}\\label\{(tab:[a-z]+)\}", body, re.S)
    tab = re.search(r"\\begin\{tabular\}.*?\\end\{tabular\}", body, re.S).group(0)
    capt = f"\n\n\\textbf{{Table {lab[c.group(2)]}.}} {c.group(1)}\n\n" if c else "\n\n\\textbf{Table 2.} Notation.\n\n"
    return "\\begin{center}" + tab + "\\end{center}" + capt
t = re.sub(r"\\begin\{table\}\[h!\]\\centering\\small(.*?)\\end\{table\}", table, t, flags=re.S)
# paragraph columns -> plain columns
t = re.sub(r"\\begin\{tabular\}\{@\{\}([^}]*(?:\{[^}]*\}[^}]*)*)@\{\}\}",
           lambda m: "\\begin{tabular}{" + re.sub(r"p\{[^}]*\}", "l", m.group(1)) + "}", t)
# two tables have spanning headers; flatten them
a = " & \\multicolumn{2}{c}{$Q_*=0.5$}"; i = t.index(a); j = t.index("$\\delta=0.05$", i)
t = t[:i] + (" & $Q_*=0.5$, fitted & $Q_*=0.5$, eq.~\\eqref{eq:CH} & $Q_*=1$, fitted & $Q_*=1$, eq.~\\eqref{eq:CH} & $Q_*=2$, fitted & $Q_*=2$, eq.~\\eqref{eq:CH}\\\\\\midrule\n") + t[j:]
t = re.sub(r"cap cost only & \\multicolumn\{2\}\{c\}\{([0-9.]+)\} & \\multicolumn\{2\}\{c\}\{([0-9.]+)\} & \\multicolumn\{2\}\{c\}\{([0-9.]+)\}",
           r"cap cost only & \1 & & \2 & & \3 & ", t)
a = " & \\multicolumn{4}{c}{$E_{0,j}(K)/t_j^2$}"; i = t.index(a); j = t.index("$K=8$ &", i)
t = t[:i] + (" & $E_{0,j}/t_j^2$, $j=2$ & $j=10$ & $j=50$ & $j=200$ & $\\|V_{j,K}\\|_{\\HS}^2$, $j=2$ & $j=10$ & $j=50$ & $j=200$\\\\\\midrule\n") + t[j:]
if "\\multicolumn" in t: raise SystemExit("unconverted \\multicolumn in markdown")
abstract = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tex, re.S).group(1)
macros = tex[tex.index("\\newcommand{\\eps}"):tex.index("\\title{")]
md = pandoc(t)
ab = pandoc(macros + "\n\\begin{document}\n" + abstract.replace("\\noindent", "") + "\n\\end{document}")

# cross-references and equation tags
def ref(m):
    n = lab.get(m.group(1), "?"); return f"({n})" if m.group(2) == "eqref" else n
md = re.sub(r'<a href="#([^"]+)" data-reference-type="(eqref|ref)" data-reference="[^"]+">.*?</a>', ref, md)
md = re.sub(r"\\label\{(eq:[^}]+)\}", lambda m: f"\\tag{{{lab[m.group(1)]}}}", md)
md = re.sub(r"\\label\{[^}]+\}", "", md)
md = re.sub(r'<span class="upright">(.*?)</span>', r"\1", md)
md = md.replace("FIGURETWOPLACEHOLDER", "![Figure 2](figure.png)")
# theorem-like numbering: pandoc numbers 1, 2, 3, ...; restore the paper's numbers
order = sorted((k for k in lab if re.match(r"(lem|prop|cor|rem):", k)), key=lambda k: tex.index("\\label{" + k + "}"))
md = re.sub(r"(\*\*|\*)(Lemma|Proposition|Corollary|Remark|Definition) (\d+)(\*\*|\*)", lambda m: f"{m.group(1)}{m.group(2)} {lab[order[int(m.group(3)) - 1]]}{m.group(4)}", md)
md = re.sub(r"\*\*Theorem (\d)\*\*", lambda m: f"**Theorem {'ABCDEFG'[int(m.group(1)) - 1]}**", md)
md = md.replace("**Hypothesis 1**", "**Hypothesis (H)**")
# section numbers
out = []; sec = 0; sub = 0; app = -1
for line in md.split("\n"):
    if line.startswith("# ") and line not in ("# References", "# Acknowledgements, AI use and licence"):
        if line.startswith("# Proofs of the kernel estimates") or app >= 0:
            app += 1; line = f"# Appendix {'ABCD'[app]}. {line[2:]}"
        else:
            sec += 1; sub = 0; line = f"# {sec}. {line[2:]}"
    elif line.startswith("## ") and app < 0:
        sub += 1; line = f"## {sec}.{sub} {line[3:]}"
    out.append(line)
md = "\n".join(out)
head = ("# Ultraviolet obstructions to gravitational clocks in null-cone quantum gravity\n\n"
        "Anonymous, 26 November 2026\n\n## Abstract\n\n" + ab.strip() + "\n\n")
open("uv-obstructions.md", "w", encoding="utf8").write(head + md)
left = len(re.findall(r"data-reference|\\label|class=\"tabular\"|<embed|\\multicolumn", md))
print(f"markdown written: {len(head + md)} characters; unresolved conversion artefacts: {left}")
