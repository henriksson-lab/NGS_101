"""
Shared page scaffolding for protocol chemistry pages.

The stylesheet lives here rather than in each protocol's build script so that every page
looks like the same publication and a fix reaches all of them. Region colours are tokens,
defined for all three theme states (bare :root, system-dark, explicitly-stamped dark);
`inf` marks how well a region is KNOWN, orthogonally to what it IS.
"""

from __future__ import annotations

import html

from chemdraw import tm_javascript

STYLE = """<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;600&family=IBM+Plex+Sans:wght@400;500;600&display=swap">
<style>
/* ---- tokens: complete light palette on bare :root ------------------------ */
:root {
  --bg:#fbfcfd; --surface:#f2f6fa; --surface-2:#e9eff5;
  --ink:#16202b; --ink-muted:#566879; --rule:#dce4ed;
  --link:#0b5fa5; --accent:#0b5fa5;
  --note-bg:#fff6e3; --note-rule:#d79a16;
  --key-bg:#eef3f8; --key-rule:#7f95aa;
  --c-p5:#08519c; --c-p7:#a50f15; --c-s5:#3d87bd; --c-s7:#e2663f;
  --c-me:#7d7d7d; --c-t7:#1f4fd8; --c-cbc:#d6417c; --c-umi:#6f58b5;
  --c-r1:#4a1486; --c-r2:#6a51a3; --c-r3:#807dba; --c-tso:#1f8a4d; --c-w1:#d6341a;
  --inf:#8a98a6;
  --mono:'IBM Plex Mono','DejaVu Sans Mono',Menlo,Consolas,monospace;
  --sans:'IBM Plex Sans','Helvetica Neue',Helvetica,Arial,sans-serif;
}
/* ---- same tokens, dark values, for system-dark (un-stamped) -------------- */
@media (prefers-color-scheme: dark) {
  :root:not([data-theme="light"]) {
    --bg:#0e1419; --surface:#161e26; --surface-2:#1d272f;
    --ink:#e2e9ef; --ink-muted:#93a4b4; --rule:#28333d;
    --link:#78b4ee; --accent:#78b4ee;
    --note-bg:#2a2214; --note-rule:#b98a1f;
    --key-bg:#17202a; --key-rule:#5a7389;
    --c-p5:#6ba6e2; --c-p7:#f0837f; --c-s5:#79bde4; --c-s7:#f59b78;
    --c-me:#9ba3ab; --c-t7:#8aa5ff; --c-cbc:#ff8ab8; --c-umi:#b0a2e8;
    --c-r1:#bda4ec; --c-r2:#b9a6e6; --c-r3:#a99ee0; --c-tso:#4fc98a; --c-w1:#ff8360;
    --inf:#78868f;
  }
}
/* ---- and again for an explicit dark choice ------------------------------ */
:root[data-theme="dark"] {
  --bg:#0e1419; --surface:#161e26; --surface-2:#1d272f;
  --ink:#e2e9ef; --ink-muted:#93a4b4; --rule:#28333d;
  --link:#78b4ee; --accent:#78b4ee;
  --note-bg:#2a2214; --note-rule:#b98a1f;
  --key-bg:#17202a; --key-rule:#5a7389;
  --c-p5:#6ba6e2; --c-p7:#f0837f; --c-s5:#79bde4; --c-s7:#f59b78;
  --c-me:#9ba3ab; --c-t7:#8aa5ff; --c-cbc:#ff8ab8; --c-umi:#b0a2e8;
  --c-r1:#bda4ec; --c-r2:#b9a6e6; --c-r3:#a99ee0; --c-tso:#4fc98a; --c-w1:#ff8360;
  --inf:#78868f;
}

body { background:var(--bg); color:var(--ink); font-family:var(--sans);
       margin:0; padding-block:0 96px; padding-inline:16px; line-height:1.5; }
.site-header { width:calc(100% + 32px); margin:0 -16px 28px; background:#000; color:#fff; }
.site-header-inner { max-width:1180px; min-height:68px; margin:0 auto; padding:10px 16px;
                     box-sizing:border-box; display:flex; align-items:center; gap:28px; }
.site-header a { color:#fff; font-weight:600; text-decoration:none; }
.site-brand { font-size:2.05rem; line-height:1; letter-spacing:.025em; white-space:nowrap; }
.site-nav { display:flex; align-items:center; gap:8px; margin-left:auto; }
.site-nav a { padding:.42em .72em; border:1px solid rgba(255,255,255,.45);
              border-radius:4px; font-size:.95rem; line-height:1; }
.site-nav a:hover { background:#fff; color:#000; }
.wrap { max-width:1180px; margin:0 auto; display:flex; flex-direction:column; gap:4px; }
.validation-warnings { max-width:88ch; margin:1em 0; padding:12px 16px;
                       background:var(--note-bg); border-left:3px solid var(--note-rule); }
.validation-warnings h3 { margin:.1em 0 .5em; }
.validation-warnings ul { margin:.3em 0; padding-left:1.5em; }
.validation-warnings li + li { margin-top:.4em; }

h1 { font-size:clamp(1.5rem,1.1rem + 1.6vw,2.1rem); font-weight:600; line-height:1.2;
     text-wrap:balance; margin:0 0 .2em; letter-spacing:-0.01em; }
.research-notes { margin:0 0 .7em; font-size:.86rem; }
.research-notes a { color:var(--ink-muted); }
h2 { font-size:1.3rem; font-weight:600; text-wrap:balance; margin:2.2em 0 .2em;
     padding-bottom:.3em; border-bottom:2px solid var(--rule); }
h3 { font-size:1rem; font-weight:600; text-wrap:balance; margin:2em 0 .3em;
     color:var(--ink); }
h3::before { content:''; display:block; width:28px; height:2px; background:var(--accent);
             margin-bottom:.6em; opacity:.55; }
p { margin:.5em 0; }
info { display:block; max-width:68ch; color:var(--ink); }
a { color:var(--link); text-underline-offset:2px; }
a:focus-visible, :focus-visible { outline:2px solid var(--accent); outline-offset:2px; }
code { font-family:var(--mono); font-size:.9em; background:var(--surface-2);
       padding:.08em .3em; border-radius:3px; }

seq { font-family:var(--mono); font-size:.86rem; display:block; margin:.4em 0 0; }
seq p { margin:.3em 0; text-indent:-2.9em; padding-left:2.9em; }

pre { overflow-x:auto; margin:.6em 0 .2em; background:var(--surface);
      border-left:3px solid var(--rule); padding:12px 14px; }
align { font-family:var(--mono); display:block; white-space:pre; }
align.long  { font-size:.74rem; line-height:1.25; }
align.small { font-size:.84rem; line-height:1.3; }
align i { color:var(--ink-muted); display:block; font-style:italic; line-height:1.5;
          margin-bottom:.7em; max-width:96ch; white-space:pre-wrap; }

/* Reaction/construct diagrams stay aligned with prose until their intrinsic content is
   wider; only then do they grow toward the viewport. Long content still scrolls. */
.chem-panel { margin:.65em 0 .25em; padding:0; min-width:0; width:100%; max-width:100%; }
.chem-panel figcaption { color:var(--ink-muted); font-style:italic; font-size:.86rem;
                         line-height:1.45; margin:0 0 .35em; max-width:96ch; }
.diagram-scroll { overflow-x:auto; overflow-y:hidden; width:max-content; min-width:100%;
                  max-width:calc(100vw - 32px); box-sizing:border-box;
                  position:relative; left:50%; transform:translateX(-50%);
                  scrollbar-gutter:stable; overscroll-behavior-inline:contain;
                  background:var(--surface); border-left:3px solid var(--rule);
                  padding:8px 10px; }
.chem-svg { display:block; max-width:none; flex:none; overflow:visible;
            font-family:var(--mono); fill:var(--ink); }
.chem-svg text { user-select:text; -webkit-user-select:text; }
.topology-svg { font-family:var(--sans); }
.topology-svg .topology-heading { fill:var(--ink); font-size:16px; font-weight:600; }
.topology-svg .topology-label { fill:var(--ink); font-size:13px; font-weight:600; }
.topology-svg .topology-end { fill:var(--ink-muted); font:12px var(--mono); }
.topology-svg .topology-comment { fill:var(--ink-muted); font-size:12px; font-style:italic; }
.topology-svg .topology-junction { fill:var(--note-rule); stroke:var(--surface); stroke-width:2; }
.topology-svg .topology-process { fill:none; stroke:var(--ink-muted); stroke-width:2; }
.topology-svg .topology-process-fill { fill:var(--ink-muted); stroke:none; }
.fold-svg .fold-pair { stroke:var(--ink-muted); stroke-width:1; opacity:.55; }
.fold-svg .fold-base { font:600 11px var(--mono); paint-order:stroke;
                       stroke:var(--surface); stroke-width:3px; stroke-linejoin:round; }
.fold-svg .fold-end { fill:var(--ink-muted); font:11px var(--mono); }
.fold-svg .fold-label { fill:var(--ink); font:12px var(--sans); }
.fold-svg .fold-ligation { stroke:var(--note-rule); stroke-width:3; }
.chem-svg.long { font-size:11.8px; }
.chem-svg.small { font-size:13.4px; }
.chem-inline-sequence { white-space:nowrap; }
.chem-selection-badge { position:fixed; z-index:1000; pointer-events:none; user-select:none;
                        padding:3px 7px; border:1px solid var(--rule); border-radius:4px;
                        background:var(--surface-2); color:var(--ink); box-shadow:0 2px 8px #0003;
                        font:600 .78rem/1.35 var(--sans); white-space:nowrap; }
.chem-strand-box { fill:var(--surface-2); stroke:var(--ink-muted); stroke-width:1; }
.chem-component { stroke:none; opacity:.34; pointer-events:none; }
.chem-component-1 { fill:var(--c-s5); }
.chem-component-2 { fill:var(--c-tso); }
.chem-component-3 { fill:var(--c-cbc); }
.chem-component-4 { fill:var(--note-rule); }
.chem-binding-span { fill:none; stroke:var(--accent); stroke-width:1.5; }
.chem-binding-label { fill:var(--ink-muted); font-family:var(--sans); font-size:.92em; }
.chem-process-arrow { stroke:var(--accent); stroke-width:2; }
.chem-process-arrowhead { fill:var(--accent); }
.chem-process-label { fill:var(--ink); font-family:var(--sans); font-weight:600; }
.chem-comment { fill:var(--ink-muted); font-family:var(--sans); font-style:italic; }
.chem-routed-strand { fill:var(--surface-2); stroke:var(--accent); stroke-width:1.4;
                      stroke-linejoin:round; }
.chem-hairpin-cap { fill:color-mix(in srgb,var(--c-r2) 18%,var(--surface)); }
.chem-hairpin-label { fill:var(--ink-muted); font-family:var(--sans); font-size:.88em; }
.chem-y-adapter-arm { fill:color-mix(in srgb,var(--c-r1) 18%,var(--surface)); }
.chem-y-adapter-rung { stroke:var(--ink-muted); stroke-width:1; opacity:.65; }
.chem-y-adapter-label { fill:var(--ink-muted); font-family:var(--sans); font-size:.84em; }
.chem-routed-base { fill:var(--ink); font:600 10px var(--mono); user-select:text;
                    paint-order:stroke; stroke:var(--surface); stroke-width:2.2px; }
.chem-workflow .chem-state-label { fill:var(--ink-muted); font-family:var(--sans);
                                   font-weight:600; }
.chem-reaction-arrow { stroke:var(--accent); stroke-width:2; }
.chem-reaction-arrowhead { fill:var(--accent); }
.chem-reaction-box { fill:var(--surface-2); stroke:var(--accent); stroke-width:1; }
.chem-reaction-label { fill:var(--ink); font-family:var(--sans); font-weight:600; }
.chem-reaction-condition { cursor:help; }
.chem-reaction-condition:focus-visible .chem-reaction-box { stroke-width:2; }
.chem-condition-tooltip {
  position:fixed; z-index:100; box-sizing:border-box;
  width:max-content; max-width:min(28rem, calc(100vw - 16px)); max-height:50vh;
  overflow:auto; overflow-wrap:anywhere; white-space:pre-wrap;
  padding:.55em .75em; border:1px solid var(--rule); border-radius:6px;
  color:var(--ink); background:var(--bg); box-shadow:0 3px 14px #0003;
  font:.88rem/1.45 var(--sans);
}
.workflow-conditions { margin:1.5em 0; }
.reaction-notes { margin:.2em 0 0; padding-left:1.5em; }
.reaction-notes li { margin:.22em 0; }
.chem-p5{fill:var(--c-p5)} .chem-p7{fill:var(--c-p7)}
.chem-s5{fill:var(--c-s5)} .chem-s7{fill:var(--c-s7)} .chem-me{fill:var(--c-me)}
.chem-t7{fill:var(--c-t7)} .chem-cbc{fill:var(--c-cbc)} .chem-umi{fill:var(--c-umi)}
.chem-r1{fill:var(--c-r1)} .chem-r2{fill:var(--c-r2)} .chem-r3{fill:var(--c-r3)}
.chem-tso{fill:var(--c-tso)} .chem-w1{fill:var(--c-w1)}
.chem-inferred { text-decoration-line:underline; text-decoration-style:dotted;
                 text-decoration-color:var(--inf); text-underline-offset:2px; }

@media print {
  .diagram-scroll { overflow:visible; width:100%; max-width:100%; left:0; transform:none; }
  .chem-svg { max-width:100%; height:auto; }
}

.legend, .caveat { padding:12px 16px; margin:1em 0; max-width:88ch; font-size:.95rem; }
.legend { background:var(--key-bg); border-left:3px solid var(--key-rule); }
.caveat { background:var(--note-bg); border-left:3px solid var(--note-rule); }

.tw { overflow-x:auto; }
table { border-collapse:collapse; margin:.8em 0; font-size:.92rem;
        font-variant-numeric:tabular-nums; }
th, td { border:1px solid var(--rule); padding:5px 12px; text-align:left; }
th { background:var(--surface); font-weight:600; }

/* region colours: what a stretch of sequence IS */
p5{color:var(--c-p5)} p7{color:var(--c-p7)} s5{color:var(--c-s5)} s7{color:var(--c-s7)}
me{color:var(--c-me)} t7{color:var(--c-t7)} cbc{color:var(--c-cbc)} umi{color:var(--c-umi)}
r1{color:var(--c-r1)} r2{color:var(--c-r2)} r3{color:var(--c-r3)} tso{color:var(--c-tso)}
w1{color:var(--c-w1)}
/* and how well it is KNOWN -- orthogonal, nests freely inside the above */
inf { border-bottom:1px dotted var(--inf); }
</style>"""


INTERACTION = """<script>
(() => {
  "use strict";
""" + tm_javascript() + """

  let badge = null;
  let queued = false;

  function hideBadge() {
    if (badge) badge.hidden = true;
  }

  function selectedSequence(selection) {
    if (!selection || selection.isCollapsed || selection.rangeCount !== 1) return null;
    const raw = selection.toString().trim();
    if (!raw || raw.length > 10000) return null;
    let sequence = raw.replace(/\\s+/g, "");
    sequence = sequence
      .replace(/^(?:5|3)[\\u2032'\\u2019][-\\u2013\\u2014]?/i, "")
      .replace(/[-\\u2013\\u2014]?(?:5|3)[\\u2032'\\u2019]$/i, "");
    if (!/^[ACGTURYSWKMBDHVN]+$/i.test(sequence)) return null;

    const node = selection.getRangeAt(0).commonAncestorContainer;
    const element = node.nodeType === Node.ELEMENT_NODE ? node : node.parentElement;
    const molecularContext = element && element.closest(
      "code, seq, align, .chem-svg, .chem-inline-sequence"
    );
    if (sequence.length < 8 && !molecularContext) return null;
    if (!molecularContext && raw !== raw.toUpperCase()) return null;
    return sequence.toUpperCase();
  }

  function updateBadge() {
    queued = false;
    const selection = window.getSelection();
    const sequence = selectedSequence(selection);
    if (!sequence) { hideBadge(); return; }

    if (!badge) {
      badge = document.createElement("div");
      badge.className = "chem-selection-badge";
      badge.setAttribute("aria-hidden", "true");
      document.body.appendChild(badge);
    }
    let label = `${sequence.length} nt`;
    if (/^[ACGT]{8,}$/.test(sequence)) {
      label += ` · Tm ${chemTm(sequence).toFixed(1)} °C`;
    }
    badge.textContent = label;
    badge.hidden = false;

    const rect = selection.getRangeAt(0).getBoundingClientRect();
    if (!rect.width && !rect.height) { hideBadge(); return; }
    const half = badge.offsetWidth / 2;
    const x = Math.max(half + 8,
      Math.min(window.innerWidth - half - 8, rect.left + rect.width / 2));
    let y = rect.bottom + 8;
    if (y + badge.offsetHeight > window.innerHeight - 8) {
      y = rect.top - badge.offsetHeight - 8;
    }
    badge.style.left = `${x}px`;
    badge.style.top = `${Math.max(8, y)}px`;
    badge.style.transform = "translateX(-50%)";
  }

  document.addEventListener("selectionchange", () => {
    if (!queued) { queued = true; requestAnimationFrame(updateBadge); }
  });
  document.addEventListener("scroll", hideBadge, true);

  document.addEventListener("DOMContentLoaded", () => {
    const steps = document.querySelectorAll(".chem-reaction-condition");
    if (!steps.length) return;

    const conditions = document.createElement("details");
    conditions.className = "workflow-conditions";
    const summary = document.createElement("summary");
    summary.textContent = "Reaction conditions";
    const list = document.createElement("ol");
    list.className = "reaction-notes";
    const tooltip = document.createElement("div");
    tooltip.className = "chem-condition-tooltip";
    tooltip.hidden = true;
    tooltip.setAttribute("aria-hidden", "true");
    document.body.append(tooltip);
    let active = null;
    function hideCondition() {
      tooltip.hidden = true;
      active = null;
    }
    function showCondition(step, note) {
      active = step;
      tooltip.textContent = note;
      tooltip.hidden = false;
      const rect = step.getBoundingClientRect();
      const width = document.documentElement.clientWidth;
      const height = document.documentElement.clientHeight;
      const left = Math.max(8, Math.min(rect.left, width - tooltip.offsetWidth - 8));
      const top = rect.bottom + tooltip.offsetHeight <= height - 8
        ? rect.bottom : Math.max(8, rect.top - tooltip.offsetHeight);
      tooltip.style.left = `${left}px`;
      tooltip.style.top = `${top}px`;
    }
    tooltip.addEventListener("pointerleave", event => {
      if (active && !active.matches(":focus") && !active.contains(event.relatedTarget)) {
        hideCondition();
      }
    });
    document.addEventListener("keydown", event => {
      if (event.key === "Escape") hideCondition();
    });
    window.addEventListener("resize", hideCondition);
    document.addEventListener("scroll", event => {
      if (event.target !== tooltip) hideCondition();
    }, true);

    const seen = new Set();
    for (const step of steps) {
      const action = step.querySelector(".chem-reaction-label").textContent;
      const note = step.querySelector("desc").textContent;
      step.addEventListener("pointerenter", () => showCondition(step, note));
      step.addEventListener("focus", () => showCondition(step, note));
      step.addEventListener("pointerleave", event => {
        if (active === step && !step.matches(":focus") && !tooltip.contains(event.relatedTarget)) {
          hideCondition();
        }
      });
      step.addEventListener("blur", () => {
        if (active === step) hideCondition();
      });
      const key = JSON.stringify([action, note]);
      if (seen.has(key)) continue;
      seen.add(key);
      const item = document.createElement("li");
      const label = document.createElement("strong");
      label.textContent = action;
      item.append(label, " — ", note);
      list.append(item);
    }
    conditions.append(summary, list);
    const container = steps[0].closest(".wrap") || document.body;
    const sequencingRun = container.querySelector(":scope > .sequencing-run");
    container.insertBefore(conditions, sequencingRun);
  });
})();
</script>"""

ASSETS = STYLE + "\n" + INTERACTION


MD_STYLE = """<style>
/* ---- extras for rendered Markdown notes --------------------------------- */
/* page.py's STYLE covers the hand-built protocol pages; these are the block
   elements only the Markdown notes use. Same tokens, so both look like one
   publication. */
.md { max-width:90ch; }
.md h4 { font-size:.95rem; font-weight:600; margin:1.6em 0 .2em; color:var(--ink); }
.md h5, .md h6 { font-size:.9rem; font-weight:600; margin:1.4em 0 .2em;
                 color:var(--ink-muted); }
.md p { max-width:82ch; }
.md ul, .md ol { max-width:82ch; padding-left:1.4em; margin:.5em 0; }
.md li { margin:.25em 0; }
.md li > ul, .md li > ol { margin:.25em 0; }
.md blockquote { margin:1em 0; padding:10px 16px; max-width:82ch;
                 background:var(--note-bg); border-left:3px solid var(--note-rule); }
.md blockquote > :first-child { margin-top:0; }
.md blockquote > :last-child { margin-bottom:0; }
.md hr { border:0; border-top:1px solid var(--rule); margin:2.4em 0; }
.md pre { max-width:100%; }
.md pre code { background:none; padding:0; font-size:.82rem; line-height:1.45; }
.md table { max-width:100%; }
.md th, .md td { vertical-align:top; }
.md td code { white-space:nowrap; }

/* breadcrumb, table of contents, footer */
.crumb { font-size:.86rem; color:var(--ink-muted); margin-bottom:1.4em; }
.crumb a { color:var(--ink-muted); }
.toc { background:var(--key-bg); border-left:3px solid var(--key-rule);
       padding:12px 18px; margin:1.4em 0 2em; max-width:82ch; font-size:.9rem; }
.toc b { display:block; font-size:.76rem; letter-spacing:.08em; text-transform:uppercase;
         color:var(--ink-muted); margin-bottom:.5em; font-weight:600; }
.toc ul { list-style:none; padding-left:0; margin:0; }
.toc li { margin:.18em 0; }
.toc li.l3 { padding-left:1.3em; font-size:.95em; }
.toc li.l3::before { content:'\\2014\\2002'; color:var(--ink-muted); }
.docfoot { margin-top:4em; padding-top:1em; border-top:1px solid var(--rule);
           font-size:.82rem; color:var(--ink-muted); }
.docfoot code { font-size:.95em; }

/* the notes' own index */
.doclist { display:grid; gap:2px; max-width:82ch; margin:1em 0; }
.doclist a { display:flex; justify-content:space-between; gap:1.5em;
             padding:7px 12px; background:var(--surface); text-decoration:none; }
.doclist a:hover { background:var(--surface-2); }
.doclist .n { color:var(--link); }
.doclist .m { color:var(--ink-muted); font-size:.85rem;
              font-variant-numeric:tabular-nums; white-space:nowrap; }
</style>"""


def site_header(home: str = "../index.html") -> str:
    """Full-width site identity and navigation shared by every published page."""
    prefix = home[:-len("index.html")] if home.endswith("index.html") else ""
    home_href = html.escape(home, quote=True)
    about_href = html.escape(prefix + "about.html", quote=True)
    annotate_href = html.escape(prefix + "annotate.html", quote=True)
    anneal_href = html.escape(prefix + "anneal.html", quote=True)
    lineage_href = html.escape(prefix + "lineage.html", quote=True)
    tm_href = html.escape(prefix + "tm.html", quote=True)
    restriction_href = html.escape(prefix + "restriction.html", quote=True)
    samplesheet_href = html.escape(prefix + "samplesheet.html", quote=True)
    return (f'<header class="site-header"><div class="site-header-inner">'
            f'<a class="site-brand" href="{home_href}" aria-label="NGS 101 home">'
            'NGS 101</a><nav class="site-nav" aria-label="Site">'
            f'<a href="{home_href}">Index</a><a href="{annotate_href}">Annotate sequence</a><a href="{samplesheet_href}">Sample-sheet indexes</a><a href="{anneal_href}">Anneal primers</a><a href="{restriction_href}">Restriction sites</a><a href="{tm_href}">Primer Tm</a><a href="{lineage_href}">Relationships</a><a href="{about_href}">About</a>'
            '</nav></div></header>')


def head(title: str, *, home: str = "../index.html", include_header: bool = True) -> str:
    """<title>, shared assets, and normally the site-wide home link."""
    header = "\n" + site_header(home) if include_header else ""
    return f"<title>{html.escape(title)}</title>\n{ASSETS}{header}"


def legend(body_html: str) -> str:
    return f'<div class="legend">\n{body_html}\n</div>'


def caveat(body_html: str) -> str:
    return f'<div class="caveat">\n{body_html}\n</div>'


def info(body_html: str) -> str:
    return f"<p><info>{body_html}</info></p>"


def table(headers, rows, scroll: bool = True) -> str:
    """A simple table; wrapped so it can scroll rather than widen the page."""
    head_html = "".join(f"<th>{h}</th>" for h in headers)
    body_html = "".join(
        "<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows)
    t = f"<table>\n<tr>{head_html}</tr>\n{body_html}\n</table>"
    return f'<div class="tw">\n{t}\n</div>' if scroll else t
