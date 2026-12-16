# Sharp noise threshold for Floquet winding at small positive sampling radii

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST).
Equal contributions (50% each): supervision and computational resources.
OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation,
checking, software and writing.

[Paper](proof.pdf) · [Source](proof.md) · [Work log](log.md) ·
[Diagnostics](check_output.txt) · [Research record](trace/actions.jsonl)

Partial solution to [PC-90037](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90037),
[statement #727](https://github.com/OpenRSI-Foundation/physics-commons/issues/727).

- Theorem on p. 1: in the stated regime the exact infimum of
  noise permitting ambiguity is sin(γ) cos(LTδ / sin(γ))
  for all sufficiently small positive δ. At tan(γ) ≥ 7/3
  finite nets still identify the winding at equality.
- Sections 1–5: match [#968](https://github.com/OpenRSI-Foundation/physics-commons/issues/968)
  using a single saturated axis, a transverse correction and
  all-time measurements on a finite net.
- Sections 6–8: any essential endpoint obstruction at equality
  would give isometric nearest directions. The limiting generator
  differences on two such rays violate the spatial bound for
  the stated gaps. The general boundary remains open.

The paper links the prior proofs, including the static calculation
and the specific sections used from #968. There is no official
checker and no numerical premise. The first two tests are from
the earlier folded-strip approach documented in the work log;
equation numbers in meridian.py refer to that draft. The last
two test the new construction and equality obstruction.
Use Python 3.12 with mpmath 1.4.1, Pandoc and TeX Live:

```sh
python3 -B meridian.py
python3 -ISB tube.py
python3 -B patch.py
python3 -B rays.py
pandoc proof.md -o proof.pdf -H style.tex -V geometry:margin=23mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

The research record gives timestamped tool calls and outputs,
including the first draft and change of method. Mixed calls
and long source texts are excerpted. Private data,
administration and unrelated work are omitted.
