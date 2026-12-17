"""EasyLab Next qPCR: explicit review, biological samples and local experiments."""
from __future__ import annotations
import copy
import itertools
import json
import re
from html import escape
from uuid import uuid4
from pathlib import Path
import pandas as pd
import streamlit as st
from paste_grid import draft_commit_receipt, draft_error_receipt, draft_offer_receipt, paste_grid
from paste_grid.validation import paste_grid_issues
from qpcr_io import ALIASES, read_table, suggested_mapping, map_columns, records, source_record, excel_results
from qpcr_storage import new_run, storage_paths, encode_package, decode_package, save_run, load_presets, save_preset, load_working_draft, save_working_draft, working_draft_enabled, reference_sets, validate_reference_sets, MAX_REFERENCE_SETS, DEFAULT_REFERENCE_SET
from qpcr_session import STEPS, changed, fresh_run, analysis_key, graph_defaults, preserve_standard_decisions, analyze_reference_sets, rows_for_reference_set
from qpcr_example import practice_data
from qpcr_workflow import prepare_wells, summarise_samples, make_standard_map, fit_curves
from qpcr_statistics import run_statistics
from qpcr_graphs import result_figure, static_figure, curve_figure, highlight_selected_sample, PALETTE, analysis_report

st.set_page_config(page_title='EasyLab Next · qPCR', page_icon='🧬', layout='wide')
st.markdown('''<style>

:root {
  --qpcr-ink: #142e2c;
  --qpcr-muted: #5a6e67;
  --qpcr-paper: #fafaf6;
  --qpcr-surface: #fffef9;
  --qpcr-line: #d7dfd8;
  --qpcr-pine: #103d3b;
  --qpcr-accent: #076453;
  --qpcr-leaf: #bbed99;
  --qpcr-accent-soft: rgba(7, 100, 83, .09);
  --qpcr-accent-border: rgba(7, 100, 83, .26);
}
.stApp { color: var(--qpcr-ink); background: var(--qpcr-paper); }
header[data-testid="stHeader"]:not(:has([data-testid="stExpandSidebarButton"])),
[data-testid="stToolbar"] > div > :not(:has([data-testid="stExpandSidebarButton"])),
#MainMenu, footer { display: none !important; }
[data-testid="stAppViewContainer"]:has([data-testid="stExpandSidebarButton"]) [data-testid="stMainBlockContainer"] {
  padding-top: 4.5rem !important;
}
[data-testid="stExpandSidebarButton"] { color: #0c584a; }
.block-container { max-width: 1420px; padding: 2rem clamp(1.25rem, 3.4vw, 3.8rem) 4rem; }
.block-container > div { gap: .75rem; }
h1, h2 { color: var(--qpcr-ink); letter-spacing: -.04em; }
h1, .stApp h1 { margin: -.25rem 0 .4rem; font-family: "Iowan Old Style", "Palatino Linotype", Georgia, serif !important; font-size: clamp(2.7rem, 4vw, 4.7rem); font-weight: 400 !important; line-height: .96; }
h2 { font-size: 1.35rem; }
h3 { color: var(--qpcr-ink); letter-spacing: -.018em; }
p { color: #40564f; }
[data-testid="stSidebar"] { background: var(--qpcr-pine); border-right: 0; color: #f7fbef; }
[data-testid="stSidebar"] * { color: inherit; }
[data-testid="stSidebar"] [data-testid="stMarkdownContainer"] p,
[data-testid="stSidebar"] .stCaption,
[data-testid="stSidebar"] [data-testid="stCaptionContainer"] p { color: #c4dfd5 !important; }
[data-testid="stSidebar"] [data-testid="stSidebarHeader"] { min-height: 2rem; height: auto; padding: 0 .75rem; }
[data-testid="stSidebar"] h1 { margin-top: .25rem; color: #fff; font-family: "Iowan Old Style", Georgia, serif; font-size: 2rem; }
[data-testid="stSidebar"] [role="radiogroup"] label { min-height: 2.45rem; margin: .15rem 0; padding: .35rem .55rem; border-radius: .55rem; }
[data-testid="stSidebar"] [role="radiogroup"] label:has(input:checked) { color: #113d35; background: var(--qpcr-leaf); font-weight: 650; }
[data-testid="stSidebar"] button { color: #173c36; background: #f8faf4; border-color: #ffffff55; }
[data-testid="stSidebar"] [data-testid="stExpander"] { border-color: #ffffff26; background: #ffffff08; }
.stCaption { line-height: 1.5; }
.stButton > button, .stDownloadButton > button { min-height: 2.6rem; border-radius: 8px; transition: background-color 160ms ease, border-color 160ms ease, box-shadow 160ms ease, transform 160ms ease; }
.stButton > button:active, .stDownloadButton > button:active { transform: translateY(1px); }
.stButton > button:focus-visible, .stDownloadButton > button:focus-visible { outline: 3px solid var(--qpcr-accent-border); outline-offset: 2px; }
.stButton > button[kind="primary"], .stDownloadButton > button[kind="primary"] { background: var(--qpcr-accent); border-color: var(--qpcr-accent); }
.stButton > button[kind="primary"]:hover { background: #034e42; border-color: #034e42; }
.stButton > button:disabled, .stButton > button:disabled:hover { color: #71847d; background: #edf1eb; border-color: #d7dfd8; opacity: 1; }
/* Streamlit renders button labels as nested Markdown paragraphs. */
.stApp button:is([kind="primary"], [kind="primaryFormSubmit"]):not(:disabled) {
  color: #fff; background: var(--qpcr-accent); border-color: var(--qpcr-accent);
}
.stApp button:is([kind="primary"], [kind="primaryFormSubmit"]):disabled {
  color: #526a62; background: #edf1eb; border-color: #d7dfd8; opacity: 1;
}
.stApp button [data-testid="stMarkdownContainer"],
.stApp button [data-testid="stMarkdownContainer"] p,
.stApp [data-testid="stSidebar"] :is(button, [role="radiogroup"] label) [data-testid="stMarkdownContainer"] p {
  color: inherit !important;
}
.stProgress > div > div > div > div { background: linear-gradient(90deg, #076453, #92cc83); }
.qpcr-stage-hero { position: relative; margin: 0 0 .75rem; padding: 1.25rem 1.4rem 1.2rem 6.4rem; overflow: hidden; border: 1px solid #c7d8cb; border-radius: 1.1rem; background: linear-gradient(105deg,#e2f0e2,#f8f6e8); }
.qpcr-stage-hero::before { position: absolute; inset: .6rem auto .6rem 1rem; width: 4.6rem; content: ""; border-radius: .85rem; background: #103d3b url("data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 90 90'%3E%3Cg fill='none' stroke='%23bbed99' stroke-width='4' stroke-linecap='round' stroke-linejoin='round'%3E%3Cpath d='M34 14h22M38 15v20L20 65c-3 6 1 11 8 11h34c7 0 11-5 8-11L52 35V15'/%3E%3Cpath d='M27 57c12-5 21 5 35 0'/%3E%3C/g%3E%3Ccircle cx='43' cy='64' r='4' fill='%23bbed99'/%3E%3Ccircle cx='53' cy='69' r='2.5' fill='%23bbed99'/%3E%3C/svg%3E") center/78% no-repeat; box-shadow: 0 8px 18px #103d3b22; }
.qpcr-stage-kicker { color: #076453; font-size: .72rem; font-weight: 720; letter-spacing: .14em; text-transform: uppercase; }
.qpcr-stage-copy { max-width: 72ch; margin-top: .25rem; color: #40564f; font-size: 1rem; line-height: 1.5; }
.qpcr-run-strip { display: flex; flex-wrap: wrap; gap: .5rem; margin: .1rem 0 1.2rem; }
.qpcr-run-chip { padding: .38rem .72rem; border: 1px solid #cfdbd1; border-radius: 999px; background: #fffef9; color: #40564f; font-size: .78rem; }
.qpcr-run-chip strong { color: #123d36; }
.qpcr-stage-insights { display: grid; grid-template-columns: repeat(4, minmax(0, 1fr)); gap: .65rem; margin: .25rem 0 1.15rem; }
.qpcr-insight { min-height: 5.2rem; padding: .8rem .9rem; border: 1px solid #d5dfd7; border-radius: .8rem; background: #fffef9; box-shadow: 0 8px 24px #103d3b08; }
.qpcr-insight-label { color: #687d75; font-size: .68rem; font-weight: 720; letter-spacing: .11em; text-transform: uppercase; }
.qpcr-insight-value { margin-top: .22rem; overflow: hidden; color: #153d37; font-family: "Iowan Old Style", Georgia, serif; font-size: 1.55rem; line-height: 1.1; text-overflow: ellipsis; white-space: nowrap; }
.qpcr-method-notes { display: grid; grid-template-columns: 1fr 1fr; gap: .65rem; margin: .2rem 0 1rem; }
.qpcr-method-note { padding: .85rem 1rem; border-left: 4px solid #91c985; border-radius: 0 .75rem .75rem 0; background: #eef5e9; color: #40564f; }
.qpcr-method-note strong { display: block; margin-bottom: .15rem; color: #123d36; }
.st-key-qpcr_import_guide { min-height: 13.5rem; padding: 1.2rem 1.25rem .4rem; border: 1px solid #cbd9ce; border-radius: 1rem; background: #fffef9; box-shadow: 0 12px 32px #103d3b0b; }
.st-key-qpcr_import_guide::before { display: block; content: "Instrument file"; margin-bottom: .15rem; color: #076453; font-size: .72rem; font-weight: 700; letter-spacing: .12em; text-transform: uppercase; }
.st-key-qpcr_practice_card { min-height: 13.5rem; padding: 1.2rem 1.15rem .4rem; border-radius: 1rem; color: #eef9f4; background-color: #123f3c; background-image: linear-gradient(#b1ecc90b 1px,transparent 1px),linear-gradient(90deg,#b1ecc90b 1px,transparent 1px); background-size: 24px 24px; }
.stApp .st-key-qpcr_practice_card :is(p, h3, [data-testid="stMarkdownContainer"]):not(button *) { color: #f0faf4 !important; }
.st-key-qpcr_practice_card::before { display: block; width: 4.4rem; height: 4.4rem; margin-bottom: .45rem; content: ""; background: url("data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 90 90'%3E%3Crect x='14' y='16' width='62' height='58' rx='8' fill='%23dff0e5' stroke='%23bbed99' stroke-width='3'/%3E%3Cg fill='%23076453'%3E%3Ccircle cx='30' cy='32' r='4'/%3E%3Ccircle cx='45' cy='32' r='4'/%3E%3Ccircle cx='60' cy='32' r='4'/%3E%3Ccircle cx='30' cy='47' r='4'/%3E%3Ccircle cx='45' cy='47' r='4'/%3E%3Ccircle cx='60' cy='47' r='4'/%3E%3Ccircle cx='30' cy='62' r='4'/%3E%3Ccircle cx='45' cy='62' r='4'/%3E%3Ccircle cx='60' cy='62' r='4'/%3E%3C/g%3E%3C/svg%3E") center/contain no-repeat; }
.st-key-qpcr_practice_card .stButton > button { color: #103d3b; background: var(--qpcr-leaf); border-color: var(--qpcr-leaf); font-weight: 650; }
[data-testid="stForm"], [data-testid="stExpander"] { border-color: #d4ddd5; border-radius: .85rem; background: #fffef9; }
[data-testid="stDataFrame"], [data-testid="stDataEditor"] { overflow: hidden; border: 1px solid #d5dfd7; border-radius: .75rem; }
[data-testid="stMetric"] { padding: .85rem; border: 1px solid #d5dfd7; border-radius: .75rem; background: #fffef9; }
.stAlert { border-radius: .75rem; }
.st-key-practice_open { --qpcr-action-art: url("data:image/svg+xml,%3Csvg%20xmlns%3D%22http%3A%2F%2Fwww.w3.org%2F2000%2Fsvg%22%20viewBox%3D%220%200%2024%2024%22%3E%3Cpath%20d%3D%22M9%202h6M10%202v7l-4.5%208.2A2.9%202.9%200%200%200%208.1%2022h7.8a2.9%202.9%200%200%200%202.6-4.8L14%209V2m-6.8%2014h9.6%22%20stroke%3D%22white%22%20fill%3D%22none%22%20stroke-width%3D%221.8%22%20stroke-linecap%3D%22round%22%20stroke-linejoin%3D%22round%22%2F%3E%3C%2Fsvg%3E"); }
.st-key-practice_calculate { --qpcr-action-art: url("data:image/svg+xml,%3Csvg%20xmlns%3D%22http%3A%2F%2Fwww.w3.org%2F2000%2Fsvg%22%20viewBox%3D%220%200%2024%2024%22%3E%3Crect%20x%3D%224%22%20y%3D%222%22%20width%3D%2216%22%20height%3D%2220%22%20rx%3D%222%22%20stroke%3D%22white%22%20fill%3D%22none%22%20stroke-width%3D%221.8%22%2F%3E%3Cpath%20d%3D%22M8%207h8M8%2012h.1m3.9%200h.1m3.9%200h.1M8%2016h.1m3.9%200h.1m3.9%200h.1%22%20stroke%3D%22white%22%20fill%3D%22none%22%20stroke-width%3D%221.8%22%20stroke-linecap%3D%22round%22%2F%3E%3C%2Fsvg%3E"); }
.st-key-practice_graphs { --qpcr-action-art: url("data:image/svg+xml,%3Csvg%20xmlns%3D%22http%3A%2F%2Fwww.w3.org%2F2000%2Fsvg%22%20viewBox%3D%220%200%2024%2024%22%3E%3Cpath%20d%3D%22M3%2020h18M5%2018V4m0%2012%204-5%203%202%205-7%22%20stroke%3D%22white%22%20fill%3D%22none%22%20stroke-width%3D%221.8%22%20stroke-linecap%3D%22round%22%20stroke-linejoin%3D%22round%22%2F%3E%3Ccircle%20cx%3D%229%22%20cy%3D%2211%22%20r%3D%221%22%20fill%3D%22white%22%2F%3E%3Ccircle%20cx%3D%2212%22%20cy%3D%2213%22%20r%3D%221%22%20fill%3D%22white%22%2F%3E%3C%2Fsvg%3E"); }
.st-key-practice_open button::before, .st-key-practice_calculate button::before, .st-key-practice_graphs button::before { content: ""; display: inline-block; flex: 0 0 1.05rem; width: 1.05rem; height: 1.05rem; margin-right: .45rem; background-color: currentColor; -webkit-mask-image: var(--qpcr-action-art); -webkit-mask-repeat: no-repeat; -webkit-mask-position: center; -webkit-mask-size: contain; mask-image: var(--qpcr-action-art); mask-repeat: no-repeat; mask-position: center; mask-size: contain; }
[data-testid="stSidebar"][aria-expanded="false"] { visibility: hidden; }
button[data-testid="stExpandSidebarButton"] { width: auto !important; gap: 4px; padding-right: 8px; }
button[data-testid="stExpandSidebarButton"]::after { content: "Steps"; font-size: .85rem; }
@media (max-width: 900px) {
  .block-container { padding: 1.25rem 1rem 3rem; }
  .qpcr-stage-hero { padding: 1rem 1rem 1rem 5.2rem; }
  .qpcr-stage-hero::before { inset: .65rem auto .65rem .65rem; width: 3.8rem; }
  h1 { font-size: 2.6rem; }
  .qpcr-stage-insights { grid-template-columns: repeat(2, minmax(0, 1fr)); }
  .qpcr-method-notes { grid-template-columns: 1fr; }
}
@media (prefers-reduced-motion: reduce) { .stButton > button, .stDownloadButton > button { transition: none; } }
</style>''', unsafe_allow_html=True)

st.markdown('''<style>
:root { --ink:#172033; --muted:#667085; --paper:#ffffff; --soft:#faf8f4; --line:#e4e7ec; --accent:#174cf5; }
.stApp { color:var(--ink); background:var(--paper); font-family:"EasyLab Sans",-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif; }
h1,h2,h3,.stApp h1 { color:var(--ink); font-family:"EasyLab Sans",-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif !important; letter-spacing:-.035em; }
.stApp h1 { margin:.12rem 0 .25rem; font-size:clamp(1.85rem,2.4vw,2.45rem); line-height:1.15; font-weight:690 !important; }
h2 { font-size:1.25rem; font-weight:650; } h3 { font-size:1.02rem; font-weight:650; }
[data-testid="stSidebar"] { background:var(--soft); border-right:1px solid var(--line); color:var(--ink); }
[data-testid="stSidebar"] * { color:inherit; }\n[data-testid="stSidebar"] [data-testid="stWidgetLabel"] p { color:var(--muted) !important; }\n[data-testid="stSidebar"] { color:var(--ink) !important; }\n[data-testid="stSidebar"] [role="radiogroup"] label,[data-testid="stSidebar"] [data-testid="stExpander"] summary,[data-testid="stSidebar"] [data-testid="stExpander"] summary *,[data-testid="stSidebar"] [data-testid="stExpander"] button,[data-testid="stSidebar"] [data-testid="stExpander"] button * { color:var(--ink) !important; }
[data-testid="stSidebar"] h1 { margin:0; font-size:1rem; }
[data-testid="stSidebar"] [data-testid="stCaptionContainer"] p,[data-testid="stSidebar"] .stCaption,[data-testid="stCaptionContainer"] p { color:var(--muted) !important; }
[data-testid="stSidebar"] [role="radiogroup"] label { min-height:2.55rem; margin:.18rem 0; padding:.45rem .65rem; border-radius:.6rem; color:#344054; transition:background-color 140ms ease,color 140ms ease; }
[data-testid="stSidebar"] [role="radiogroup"] label:has(input:checked) { color:#123bb8; background:#e9efff; font-weight:650; }
[data-testid="stSidebar"] [role="radiogroup"] label:hover { background:#f0f2f5; }
[data-testid="stSidebar"] button { color:var(--ink); background:#fff; border-color:var(--line); }\n[data-testid="stSidebar"] button [data-testid="stMarkdownContainer"] p { color:var(--ink) !important; }\np { color:#344054; }
[data-testid="stSidebar"] [data-testid="stExpander"] { border-color:var(--line); border-radius:.65rem; background:#fff; }
.stButton > button,.stDownloadButton > button { border-radius:8px; border-color:#d0d5dd; transition:background-color 140ms ease,border-color 140ms ease,box-shadow 140ms ease,transform 140ms ease; }
.stButton > button:focus-visible,.stDownloadButton > button:focus-visible { outline:3px solid #174cf54d; outline-offset:2px; }
.stButton > button[kind="primary"],.stDownloadButton > button[kind="primary"],.stApp button:is([kind="primary"],[kind="primaryFormSubmit"]):not(:disabled) { color:#fff; background:var(--accent); border-color:var(--accent); }
.stButton > button[kind="primary"]:hover,.stApp button:is([kind="primary"],[kind="primaryFormSubmit"]):not(:disabled):hover { background:#103cc8; border-color:#103cc8; }
.stButton > button:disabled,.stButton > button:disabled:hover { color:#98a2b3; background:#f2f4f7; border-color:#e4e7ec; opacity:1; }
.stApp button [data-testid="stMarkdownContainer"],.stApp button [data-testid="stMarkdownContainer"] p { color:inherit !important; }
.qpcr-stage-hero { margin:0 0 .15rem; padding:.1rem 0 .55rem; border:0; border-bottom:1px solid var(--line); border-radius:0; background:transparent; }
.qpcr-stage-hero::before { display:none; }
.qpcr-stage-kicker { color:var(--accent); font-size:.72rem; font-weight:680; letter-spacing:.06em; text-transform:uppercase; }
.qpcr-stage-copy { color:var(--muted); font-size:.92rem; }
.qpcr-run-strip { gap:.3rem .85rem; margin:.05rem 0 .55rem; }
.qpcr-run-chip { padding:0; border:0; border-radius:0; background:transparent; color:var(--muted); font-size:.76rem; }
.qpcr-run-chip strong { color:#344054; }
.qpcr-stage-insights { gap:.55rem; margin:.2rem 0 .8rem; }
.qpcr-insight { min-height:4rem; padding:.55rem .7rem; border-color:var(--line); border-radius:.65rem; background:#fff; box-shadow:none; }
.qpcr-insight-label { color:var(--muted); letter-spacing:.055em; }
.qpcr-insight-value { color:var(--ink); font-family:inherit; font-size:1.3rem; font-weight:620; }
.qpcr-method-notes { gap:.65rem; margin:.15rem 0 .8rem; }
.qpcr-method-note { padding:.75rem .9rem; border:1px solid var(--line); border-left:3px solid #91a9ff; border-radius:.55rem; background:var(--soft); color:#475467; }
.qpcr-method-note strong { color:var(--ink); }
.st-key-qpcr_import_guide { border-color:var(--line); border-radius:.8rem; background:#fff; box-shadow:none; }
.st-key-qpcr_import_guide::before { color:var(--accent); }
.st-key-qpcr_practice_card { border:1px solid var(--line); border-radius:.8rem; color:var(--ink); background:var(--soft); background-image:none; }
.stApp .st-key-qpcr_practice_card :is(p,h3,[data-testid="stMarkdownContainer"]):not(button *) { color:var(--ink) !important; }
.st-key-qpcr_practice_card::before { display:none; }
.st-key-qpcr_practice_card .stButton > button { color:#fff; background:var(--accent); border-color:var(--accent); }
[data-testid="stForm"],[data-testid="stExpander"] { border-color:var(--line); border-radius:.7rem; background:#fff; }
[data-testid="stDataFrame"],[data-testid="stDataEditor"] { border-color:var(--line); border-radius:.65rem; }
[data-testid="stMetric"] { border-color:var(--line); border-radius:.65rem; background:#fff; }
.qpcr-run-header { display:flex; flex-direction:column; gap:.05rem; padding:.1rem 0 .45rem; }
.qpcr-run-header strong { color:var(--ink); font-size:1.1rem; letter-spacing:-.02em; }
.qpcr-run-header span { color:var(--muted); font-size:.77rem; }
.qpcr-practice-pill { display:inline-flex; margin:.25rem 0 .35rem; padding:.3rem .6rem; border:1px solid #d6defd; border-radius:999px; color:#344a9b; background:#f3f5ff; font-size:.75rem; font-weight:580; }\n.qpcr-inspector { padding:.25rem .25rem 0 .9rem; border-left:1px solid var(--line); }
.qpcr-graph-heading { display:flex; flex-wrap:wrap; align-items:center; gap: .45rem .85rem; margin:.6rem 0 .1rem; }
.qpcr-graph-heading h1 { margin:0; padding:0; font-size:1.75rem; line-height:1.25; }
.qpcr-graph-heading .qpcr-practice-pill { margin:0; }
.qpcr-inspector-title { margin:.1rem 0 .8rem; color:var(--ink); font-size:1.05rem; font-weight:680; }
.qpcr-inspector-section { margin:1rem 0 .55rem; padding-top:.7rem; border-top:1px solid var(--line); color:var(--ink); font-size:.9rem; font-weight:660; }
.qpcr-sample-value { color:var(--ink); font-size:1.65rem; font-weight:680; letter-spacing:-.04em; }
.qpcr-sample-meta { color:var(--muted); font-size:.82rem; }
.st-key-qpcr_graph_view { margin:.1rem 0 .45rem; border-bottom:1px solid var(--line); }
.st-key-qpcr_graph_view [role="radiogroup"] { gap:1.1rem; }
.st-key-qpcr_graph_view [role="radiogroup"] label { min-height:2.5rem; padding:.45rem .15rem; border-radius:0; color:var(--muted); }
.st-key-qpcr_graph_view [role="radiogroup"] label:has(input:checked) { color:var(--accent); font-weight:650; box-shadow:inset 0 -2px var(--accent); }
.qpcr-inspector [data-testid="stMetric"] { margin:.2rem 0; padding:.4rem .6rem; }
@media(max-width:900px){.qpcr-inspector{padding:.8rem 0 0;border-left:0;border-top:1px solid var(--line);}}
@media(prefers-reduced-motion:reduce){.stButton>button,.stDownloadButton>button,[data-testid="stSidebar"] [role="radiogroup"] label{transition:none;}}
</style>''', unsafe_allow_html=True)

try:
    paths = storage_paths()
except ValueError as exc:
    st.error(str(exc))
    st.stop()
if 'run' not in st.session_state:
    st.session_state.run = new_run()
    st.session_state.undo = []
    st.session_state.generation = 0
    st.session_state.draft_offer = None
    st.session_state.draft_offer_baseline = ''
    st.session_state.draft_error = ''
    st.session_state.draft_write_blocked = False
    if working_draft_enabled():
        try:
            draft = load_working_draft()
            if draft:
                saved_run = draft['run']
                has_content = bool(
                    draft['pasteText'].strip()
                    or saved_run.get('revision', 0)
                    or saved_run.get('raw')
                    or saved_run.get('sources')
                    or saved_run.get('wells')
                    or saved_run.get('results')
                    or saved_run.get('name') != 'Untitled experiment'
                )
                if has_content:
                    st.session_state.draft_offer = draft
        except (ValueError, OSError) as exc:
            st.session_state.draft_error = str(exc)
            st.session_state.draft_write_blocked = True
if 'next_step' in st.session_state:
    st.session_state.step = st.session_state.pop('next_step')
run = st.session_state.run
key = f"{run['runId']}-{run['revision']}-{st.session_state.generation}"

def frame(name):
    return pd.DataFrame(run.get(name, []))

def apply(updates, stage, next_step=None, approve=True):
    candidate = changed(run, updates, stage)
    if not approve:
        candidate['approvals'].pop(str(stage),None)
    try:
        encode_package(candidate)
    except ValueError as exc:
        st.error(str(exc))
        st.stop()
    st.session_state.undo = (st.session_state.undo + [copy.deepcopy(run)])[-15:]
    st.session_state.run = candidate
    if next_step is not None:
        st.session_state.next_step = STEPS[next_step]
    st.rerun()

def replace_run(value):
    st.session_state.undo = (st.session_state.undo + [copy.deepcopy(run)])[-15:]
    st.session_state.run = value
    st.session_state.generation += 1
    st.session_state.next_step = STEPS[0]
    st.rerun()

def need_wells():
    if not run['wells']:
        st.info('Import and confirm a well table first.')
        st.stop()

def result_tables():
    return {name: pd.DataFrame(value) for name, value in run['results'].items() if isinstance(value, list)}

def csv_download(label, data, filename, sep=','):
    st.download_button(label, data.to_csv(index=False,sep=sep), filename, 'text/csv' if sep==',' else 'text/tab-separated-values', icon=':material/download:')

def reference_file_tag(reference):
    name = re.sub(r'[^a-z0-9]+', '-', reference['name'].casefold()).strip('-')
    identifier = re.sub(r'[^a-zA-Z0-9]+', '', reference['id'])[:8]
    return f'{name[:36] or "set"}-{identifier or "reference"}'


def import_data(files):
    tables, sources = [], []
    names = [f[0] for f in files]
    if len(names) != len(set(names)):
        raise ValueError('Files have repeated names. Give each plate file a distinct name before importing.')
    for filename, data in files:
        table, details = read_table(data, filename)
        table['OriginalFile'] = filename
        if not suggested_mapping(table)['Plate']:
            table['Plate'] = Path(filename).stem
        tables.append(table)
        sources.append(source_record(filename, data, details))
    raw = pd.concat(tables, ignore_index=True).fillna('')
    settings = copy.deepcopy(run['settings'])
    settings.pop('reference_sets', None)
    settings.pop('target_assays', None)
    settings.update(references=[],calibrators=[],allow_extrapolation=False,efficiency_confirmed=False)
    apply({'sources': sources, 'raw': records(raw), 'wells': [], 'standards': [], 'settings':settings, 'practice':False}, 0, approve=False)

with st.sidebar:
    draft_offer = st.session_state.get('draft_offer')
    if draft_offer:
        with st.container(border=True):
            st.markdown('#### Recover working draft')
            st.caption(f"{draft_offer['run']['name']} · revision {draft_offer['run']['revision']}. This is separate from saved experiment revisions.")
            recover, start_fresh = st.columns(2)
            if recover.button('Recover draft', type='primary', width='stretch'):
                restored = draft_offer['run']
                st.session_state.run = restored
                st.session_state.undo = []
                st.session_state.generation += 1
                restored_key = f"{restored['runId']}-{restored['revision']}-{st.session_state.generation}"
                st.session_state[f'{restored_key}_pasted_table'] = draft_offer['pasteText']
                st.session_state.draft_offer = None
                st.session_state.next_step = STEPS[0]
                st.rerun()
            if start_fresh.button('Start fresh', width='stretch'):
                st.session_state.draft_offer = None
                st.rerun()
    if st.session_state.get('draft_error'):
        st.warning(st.session_state.draft_error)
        if st.button('Start a new working draft'):
            st.session_state.draft_error = ''
            st.session_state.draft_write_blocked = False
            st.rerun()
    st.caption(f"{run['name']} · rev {run['revision']}")
    st.radio(
        'Analysis steps',
        STEPS,
        key='step',
        format_func=lambda step: f'{STEPS.index(step)+1}. {step}',
    )
    approved_steps = [name for index, name in enumerate(STEPS) if str(index) in run['approvals']]
    st.caption(f'{len(approved_steps)} of {len(STEPS)} steps reviewed')
    with st.expander('Experiment options'):
        with st.popover('Reset review'):
            st.caption('Reset this step and any dependent results. Imported values stay in place.')
            if st.button('Reset step review', icon=':material/refresh:'):
                current_stage = STEPS.index(st.session_state.step)
                result = changed(run, {}, current_stage)
                result['approvals'].pop(str(current_stage), None)
                if current_stage <= 4:
                    result['results'] = {}
                    result['statistics'] = {}
                if current_stage == 0:
                    result.update(raw=[], sources=[], wells=[], standards=[])
                replace_run(result)
        confirm_reset = st.checkbox('Start a new experiment')
        if st.button('Confirm new experiment', icon=':material/add_circle:', disabled=not confirm_reset):
            replace_run(fresh_run(run))
    with st.expander('Open experiment'):
        package = st.file_uploader('Experiment package', type=['json'], key='open_package')
        if package and st.button('Open package', icon=':material/folder_open:'):
            try:
                replace_run(decode_package(package.getvalue()))
            except (ValueError, TypeError) as exc:
                st.error(str(exc))
        directory = paths['data'] / 'experiments'
        saved = sorted([path for path in directory.glob('*.easylab.json') if not path.is_symlink()], key=lambda path:path.stat().st_mtime, reverse=True) if directory.exists() else []
        if saved:
            saved_name = st.selectbox('Saved locally', [path.name for path in saved])
            if st.button('Open local experiment', icon=':material/folder_open:'):
                try:
                    replace_run(decode_package((directory / saved_name).read_bytes()))
                except (ValueError, TypeError) as exc:
                    st.error(str(exc))
    with st.expander('Local storage'):
        st.caption('Experiments and preferences are stored only in the separate Next folders below. Download a package for a portable backup.')
        st.code(str(paths['data']), language=None)
        st.code(str(paths['settings']), language=None)
    st.caption('Practice data are fictional. Originals are kept inside each saved experiment package.')

header_left, header_undo, header_export = st.columns([6,1,1.45], vertical_alignment='center')
with header_left:
    st.markdown(
        f'''<div class="qpcr-run-header"><strong>{escape(str(run['name']))}</strong>
        <span>Revision {run['revision']} · {len(run.get('sources', []))} source files</span></div>''',
        unsafe_allow_html=True,
    )
if header_undo.button('Undo', disabled=not st.session_state.undo, width='stretch'):
    st.session_state.run = st.session_state.undo.pop()
    st.session_state.generation += 1
    st.rerun()
if header_export.button('Save & export →', type='primary', width='stretch'):
    st.session_state.step = STEPS[6]
    st.rerun()

stage = STEPS.index(st.session_state.step)
STAGE_DESCRIPTIONS = [
    'Bring in instrument results and make the column meanings explicit before any calculation begins.',
    'Give every biological sample a stable identity across plates, assays and experimental groups.',
    'Inspect technical wells one by one. Measurements stay visible even when you exclude them.',
    'Choose standards, reference sets and calibrators, then record the assumptions you accept.',
    'Calculate both supported methods and review eligibility at the biological-sample level.',
    'Build the figure and statistical comparison around one clearly named biological endpoint.',
    'Save a reopenable experiment and export the reviewed results with their decisions attached.',
]
if stage == 5:
    badge = '<span class="qpcr-practice-pill">Fictional practice data</span>' if run.get('practice') else ''
    st.markdown(
        f'''<div class="qpcr-graph-heading qpcr-active-step" data-step="6">
          <h1>{escape(STEPS[stage])}</h1>{badge}
        </div>''', unsafe_allow_html=True,
    )
else:
    st.markdown(
        f'''<section class="qpcr-stage-hero" aria-label="Current analysis step">
          <div class="qpcr-stage-kicker qpcr-active-step" data-step="{stage + 1}" role="status">Step {stage + 1} of {len(STEPS)} · reviewed workflow</div>
          <div class="qpcr-stage-copy">{STAGE_DESCRIPTIONS[stage]}</div>
        </section>''',
        unsafe_allow_html=True,
    )
    st.title(STEPS[stage])
    if run.get('practice'):
        st.markdown('<div class="qpcr-practice-pill" role="status">Practice experiment · fictional observations</div>', unsafe_allow_html=True)

if stage > 0 and stage != 5:
    wells_overview = frame('wells')
    settings_overview = run.get('settings', {})
    results_overview = result_tables()
    if stage == 1:
        insight_items = [
            ('Biological identities', wells_overview.get('SampleId', pd.Series(dtype=str)).replace('', pd.NA).nunique()),
            ('Plates', wells_overview.get('Plate', pd.Series(dtype=str)).nunique()),
            ('Assays', wells_overview.get('Gene', pd.Series(dtype=str)).nunique()),
            ('Groups', wells_overview.get('Group', pd.Series(dtype=str)).replace('', pd.NA).nunique()),
        ]
    elif stage == 2:
        kept = wells_overview.get('Keep', pd.Series(dtype=bool)).fillna(False).astype(bool)
        issues = wells_overview.get('Issue', pd.Series(dtype=str)).fillna('').str.strip()
        cq_status = wells_overview.get('CqStatus', pd.Series(dtype=str)).fillna('')
        insight_items = [
            ('Wells to review', len(wells_overview)),
            ('Retained', int(kept.sum())),
            ('Needs attention', int(issues.ne('').sum())),
            ('Undetermined', int(cq_status.str.contains('undetermined', case=False).sum())),
        ]
    elif stage == 3:
        insight_items = [
            ('Standard levels', len(frame('standards'))),
            ('Reference sets', len(reference_sets(settings_overview))),
            ('Calibrators', len(settings_overview.get('calibrators', []))),
            ('Target assays', len(settings_overview.get('target_assays', [])) or 'Choose below'),
        ]
    elif stage == 4:
        standard_results = results_overview.get('standard_results', pd.DataFrame())
        ddcq_results = results_overview.get('ddcq_results', pd.DataFrame())
        insight_items = [
            ('Reviewed wells', len(wells_overview)),
            ('Standard-curve endpoints', len(standard_results)),
            ('Delta-delta Cq endpoints', len(ddcq_results)),
            ('Methods ready', int(not standard_results.empty) + int(not ddcq_results.empty)),
        ]
    elif stage == 5:
        graph_overview = run.get('graph', {})
        insight_items = [
            ('Reference sets', len(reference_sets(settings_overview))),
            ('Current method', graph_overview.get('method', 'Choose below')),
            ('Scale', graph_overview.get('scale', 'Linear')),
            ('Biological wells', int(wells_overview.get('Type', pd.Series(dtype=str)).eq('Sample').sum())),
        ]
    else:
        insight_items = [
            ('Revision', run.get('revision', 0)),
            ('Source files', len(run.get('sources', []))),
            ('Reviewed wells', len(wells_overview)),
            ('Result tables', len(results_overview)),
        ]
    st.markdown(
        '<section class="qpcr-stage-insights" aria-label="Current step summary">' + ''.join(
            f'<div class="qpcr-insight"><div class="qpcr-insight-label">{escape(str(label))}</div>'
            f'<div class="qpcr-insight-value">{escape(str(value))}</div></div>'
            for label, value in insight_items
        ) + '</section>',
        unsafe_allow_html=True,
    )

if stage == 3:
    st.markdown(
        '''<section class="qpcr-method-notes" aria-label="Supported normalization methods">
          <div class="qpcr-method-note"><strong>Standard curve</strong>Uses the fitted quantity for each assay, then normalizes the target to the chosen reference set.</div>
          <div class="qpcr-method-note"><strong>Delta-delta Cq</strong>Compares calibrated Cq differences and requires an explicit efficiency assumption.</div>
        </section>''',
        unsafe_allow_html=True,
    )

if stage == 0:
    raw = frame('raw')
    st.write('Bring in the instrument export, then check which columns describe each well. Every row stays available for review.')
    if raw.empty:
        left,right = st.columns([3,1])
        with left:
            with st.container(key='qpcr_import_guide'):
                st.markdown('### Add instrument results')
                st.caption('CSV, TSV, text or Excel well tables. You can combine plates when each file has a different name.')
                files = st.file_uploader('Instrument Results or well tables', type=['csv','tsv','txt','xlsx'], accept_multiple_files=True)
                if st.button('Preview files', icon=':material/preview:', disabled=not files):
                    try:
                        import_data([(f.name, f.getvalue()) for f in files])
                    except (ValueError, UnicodeError, pd.errors.ParserError) as exc:
                        st.error(f'Could not read the table: {exc}')
        with right:
            with st.container(key='qpcr_practice_card'):
                st.markdown('### Learn with a plate')
                st.caption('Open a fictional experiment and follow the complete review, calculation and export sequence.')
                if st.button('Open practice experiment', key='practice_open'):
                    example = practice_data()
                    value = fresh_run(run)
                    value.update(name='Practice · target expression', practice=True, raw=records(example), sources=[source_record('practice.csv',example.to_csv(index=False).encode(),'Fictional example')])
                    replace_run(value)
        with st.expander('Paste or edit a table'):
            paste_value = st.session_state.get(f'{key}_pasted_table', '')
            pasted = paste_grid(
                paste_value,
                label='Instrument table with a header row',
                issues=paste_grid_issues(paste_value),
                placeholder='Well\tGene\tLabel\tCq\nA1\tTarget\tSample 1\t22.4',
                has_header=True,
                min_columns=4,
                key=f'{key}-paste-grid',
            )
            st.session_state[f'{key}_pasted_table'] = pasted
            if pasted != paste_value:
                st.rerun()
            if st.button('Preview pasted table', icon=':material/preview:', disabled=not pasted.strip()):
                try:
                    import_data([('Pasted plate.tsv',pasted.encode())])
                except (ValueError, pd.errors.ParserError) as exc:
                    st.error(str(exc))
    if not raw.empty:
        st.subheader(f'{len(raw)} imported rows')
        st.dataframe(raw, hide_index=True, width='stretch')
        mapping = suggested_mapping(raw)
        with st.form(f'columns-{key}'):
            selections = {}
            columns = st.columns(3)
            for i,(target,default) in enumerate(mapping.items()):
                options = [''] + list(raw.columns)
                selections[target] = columns[i%3].selectbox(target, options, index=options.index(default), help='Blank optional fields remain unknown. Biological SampleId is different from the instrument label.')
            st.caption('Required: Well, Gene, Label and Cq. If Type is blank, labels suggesting standards or controls are proposed automatically; confirm them at the next step.')
            if st.form_submit_button('Confirm columns', type='primary'):
                try:
                    wells = prepare_wells(map_columns(raw, selections))
                    apply({'wells': records(wells), 'standards': []}, 0, 1)
                except ValueError as exc:
                    st.error(str(exc))

elif stage == 1:
    need_wells()
    st.write('Give each biological sample a stable identity. Reused labels on different plates stay separate unless you deliberately assign the same SampleId. Use a new identity for a different tissue or batch. For paired measurements, give each condition its own SampleId and share a PairId across the matched samples.')
    wells = frame('wells')
    identity_columns = ['Plate','Label','Tissue','Batch','Type','SampleId','Group','PairId']
    for context in ['Tissue','Batch']:
        if context not in wells:
            wells[context] = ''
    identity = wells[identity_columns].fillna('').drop_duplicates().reset_index(drop=True)
    with st.expander('Add a separate sample-information table'):
        metadata = st.file_uploader('Sample information (Plate, Label, SampleId, Group, PairId, Tissue, Batch)', type=['csv','tsv','txt','xlsx'])
        if metadata:
            try:
                info,_ = read_table(metadata.getvalue(),metadata.name)
                st.dataframe(info,hide_index=True)
                mode = st.radio('Match records by', ['Plate and Label','Plate and Well','Plate, Label, Tissue and Batch','Label across plates (explicit)'])
                on = {'Plate and Label':['Plate','Label'],'Plate and Well':['Plate','Well'],'Plate, Label, Tissue and Batch':['Plate','Label','Tissue','Batch'],'Label across plates (explicit)':['Label']}[mode]
                if not all(c in info for c in on):
                    st.warning('The matching columns must have the exact headings shown above.')
                elif info.duplicated(on).any():
                    st.error('More than one sample-information row matches an identity. Resolve these duplicates first.')
                else:
                    joined = wells[on].drop_duplicates().merge(info,on=on,how='left',indicator=True)
                    unmatched = int((joined['_merge'] == 'left_only').sum())
                    st.caption(f'{len(joined)-unmatched} mapped identities; {unmatched} without a matching record.')
                    if st.button('Apply sample information', icon=':material/check:'):
                        lookup = info.set_index(on)
                        for index,row in wells.iterrows():
                            token = tuple(row[c] for c in on) if len(on)>1 else row[on[0]]
                            if token in lookup.index:
                                context_changed = any(c in info and str(lookup.loc[token,c]) != str(row.get(c,'')) for c in ['Tissue','Batch'])
                                for c in ['SampleId','Group','PairId','Type','Tissue','Batch']:
                                    if c in info:
                                        wells.at[index,c] = str(lookup.loc[token,c])
                                if context_changed and 'SampleId' not in info and str(row.SampleId).startswith('auto:'):
                                    wells.at[index,'SampleId'] = ''
                        sources = run['sources']+[source_record(metadata.name,metadata.getvalue(),'Sample information')]
                        apply({'wells':records(prepare_wells(wells)), 'sources':sources},0)
            except (ValueError, KeyError, pd.errors.ParserError) as exc:
                st.error(f'Sample information needs correction: {exc}')
    with st.form(f'identities-{key}'):
        edited = st.data_editor(identity, disabled=['Plate','Label'], num_rows='fixed', hide_index=True, width='stretch',
            column_config={'Type':st.column_config.SelectboxColumn(options=['Sample','Standard','Negative','Positive','Control','Blank']), 'SampleId':st.column_config.TextColumn(help='The same biological sample across target and reference assays must have the same identity.'), 'PairId':st.column_config.TextColumn(help='Only fill this for explicitly matched subjects in a paired comparison.')})
        if st.form_submit_button('Confirm sample map', type='primary'):
            original_wells = wells[identity_columns].fillna('')
            for index, row in edited.iterrows():
                prior = identity.loc[index]
                mask = (original_wells == prior).all(axis=1)
                for c in ['Type','SampleId','Group','PairId','Tissue','Batch']:
                    wells.loc[mask,c] = row[c]
                if any(row[c] != prior[c] for c in ['Tissue','Batch']) and row.SampleId == prior.SampleId and str(prior.SampleId).startswith('auto:'):
                    wells.loc[mask,'SampleId'] = ''
            prepared = prepare_wells(wells)
            generated = records(make_standard_map(prepared,top=run['settings']['top'],factor=run['settings']['factor']))
            apply({'wells':records(prepared),'standards':preserve_standard_decisions(generated,run['standards'])},1,2)
    st.caption('Standards, controls and samples are counted separately. Unresolved rows remain visible in well review.')
    st.dataframe(wells.groupby(['Plate','Type'],dropna=False).size().reset_index(name='Wells'),hide_index=True)

elif stage == 2:
    need_wells()
    st.write('Review technical wells before combining biological samples. A warning asks for your attention; it does not remove a measurement.')
    wells = frame('wells')
    st.caption('Exclusions below apply only to the selected well. Give a short reason for each exclusion; excluded and undetermined observations remain in the package.')
    columns = [c for c in ['RowId','Plate','Well','Gene','Type','Label','SampleId','OriginalCq','CqStatus','Issue','Keep','Reason'] if c in wells]
    with st.form(f'wells-{key}'):
        review_display = wells[columns].copy()
        review_display['OriginalCq'] = review_display['OriginalCq'].fillna('').astype(str)
        edited = st.data_editor(review_display, disabled=[c for c in columns if c not in ['Keep','Reason']],num_rows='fixed',hide_index=True,width='stretch')
        if st.form_submit_button('Confirm well review',type='primary'):
            wells[['Keep','Reason']] = edited[['Keep','Reason']]
            if ((~wells.Keep.astype(bool)) & wells.Reason.fillna('').str.strip().eq('')).any():
                st.error('Give a reason for every excluded well.')
            else:
                apply({'wells':records(prepare_wells(wells))},2,3)
    with st.expander('Original instrument fields'):
        st.dataframe(frame('raw').astype(str),hide_index=True,width='stretch')
    st.subheader('Biological sample summaries')
    st.dataframe(summarise_samples(wells,threshold=run['settings']['threshold']), hide_index=True, width='stretch')
    st.caption('Technical wells are averaged first. One retained numeric well may be used with a note; all-undetermined samples have no endpoint.')

elif stage == 3:
    need_wells()
    st.write('Choose the standards, reference genes and calibrators for this experiment. Standard-curve ratios and calibrator-relative fold changes are separate results.')
    with st.expander('How the two methods calculate expression'):
        st.write('Standard curves: average retained technical Cqs, invert the plate-specific curve, then divide target quantity by the geometric mean of the selected reference quantities. A separate fold-change endpoint divides this ratio by the arithmetic mean of the selected biological calibrators.')
        st.write('ΔΔCq: subtract the mean reference Cq from each target mean Cq, subtract the equally weighted calibrator mean ΔCq, then calculate 2 to the power of minus ΔΔCq. This assumes near-100%, similar amplification efficiencies. The calibrator fold changes have a geometric mean of one; their arithmetic mean need not be one.')
        st.write('A missing or withheld reference prevents that sample’s normalized endpoint. Range and efficiency warnings remain visible and must be reviewed before conclusions are drawn.')
    wells = frame('wells')
    settings = copy.deepcopy(run['settings'])
    with st.expander('Preset and editable standard series'):
        try:
            presets = load_presets()
        except (ValueError, OSError):
            presets = {}
            st.warning('Saved presets could not be read; the current experiment is preserved.')
        names = ['Meghamsh — reviewed qPCR','Legacy — 256, fourfold']+list(presets)
        name = st.selectbox('Preset',names)
        if st.button('Apply preset settings', icon=':material/tune:'):
            selected = presets.get(name,{}).get('settings',{'top':256. if name.startswith('Legacy') else 16384.,'factor':4.,'threshold':.75})
            settings.update(selected,preset=name)
            apply({'settings':settings,'standards':preserve_standard_decisions(records(make_standard_map(wells,top=settings['top'],factor=settings['factor'])),run['standards'],preserve_concentrations=False)},2,approve=False)
        with st.form(f'series-{key}'):
            top = st.number_input('Top standard (arbitrary units)',min_value=.000001,value=float(settings['top']),format='%.6f')
            factor = st.number_input('Serial dilution factor',min_value=1.000001,value=float(settings['factor']))
            threshold = st.number_input('Technical-well Cq difference warning',min_value=0.,value=float(settings['threshold']),step=.05)
            efficiency_min = st.number_input('Lower efficiency warning (%)',min_value=0.,value=float(settings['efficiency_min']))
            efficiency_max = st.number_input('Upper efficiency warning (%)',min_value=0.,value=float(settings['efficiency_max']))
            efficiency_difference = st.number_input('Between-assay efficiency difference warning (percentage points)',min_value=0.,value=float(settings['efficiency_difference']))
            if st.form_submit_button('Apply series and warning threshold'):
                if efficiency_max <= efficiency_min:
                    st.error('The upper efficiency warning must be greater than the lower warning.')
                    st.stop()
                settings.update(top=top,factor=factor,threshold=threshold,efficiency_min=efficiency_min,efficiency_max=efficiency_max,efficiency_difference=efficiency_difference)
                apply({'settings':settings,'standards':preserve_standard_decisions(records(make_standard_map(wells,top=top,factor=factor)),run['standards'],preserve_concentrations=False)},2,approve=False)
    standards = frame('standards')
    if standards.empty:
        standards = make_standard_map(wells,top=settings['top'],factor=settings['factor'])
    curves, points = fit_curves(wells,standards)
    if not curves.empty:
        efficiencies = pd.to_numeric(curves.EfficiencyPercent,errors='coerce').dropna()
        if ((efficiencies < settings['efficiency_min']) | (efficiencies > settings['efficiency_max'])).any():
            st.warning('One or more fitted efficiencies fall outside your warning limits. Check dilution preparation and assay behavior before accepting the ΔΔCq assumptions.')
        if len(efficiencies)>1 and efficiencies.max()-efficiencies.min()>settings['efficiency_difference']:
            st.warning('Assay efficiencies differ by more than your warning threshold. The equal-efficiency assumption needs explicit scientific review; accepting it does not correct that difference.')
    saved_sets = reference_sets(settings)
    set_count = st.number_input(
        'Number of reference sets', min_value=1, max_value=MAX_REFERENCE_SETS,
        value=len(saved_sets), step=1, key=f'reference-count-{key}',
        help='Choose the number of sets before editing. For separate 18S and CYC1 results, choose two sets with one gene in each.',
    )
    with st.form(f'methods-{key}'):
        st.subheader('Assay-specific standard selection')
        st.caption('Edit quantities and include any suitable subset, including non-contiguous levels. Excluded standards need a reason.')
        edited = st.data_editor(standards,disabled=[c for c in standards if c not in ['Concentration','Include','Reason']],num_rows='fixed',hide_index=True,width='stretch')
        genes = sorted(wells.Gene.dropna().unique().tolist())
        sample_ids = sorted(wells.loc[wells.Type.eq('Sample'),'SampleId'].dropna().unique().tolist())
        calibrators = st.multiselect('Calibrator biological samples',sample_ids,default=[r for r in settings['calibrators'] if r in sample_ids],help='Select every biological sample in the intended baseline group. Each sample receives equal weight.')
        st.subheader('Reference sets')
        target_assays = st.multiselect(
            'Target assays', genes, default=[gene for gene in settings.get('target_assays', []) if gene in genes],
            help='For multiple reference sets, select the same targets to compare across all sets. Leave blank in a single set to use all non-reference assays.',
        )
        st.caption('Each set gives its own results. Select several genes in one set only when you want a combined reference. The same calibrators are used for all sets.')
        edited_sets = []
        for i in range(set_count):
            previous = saved_sets[i] if i < len(saved_sets) else {}
            st.markdown(f'**Reference set {i + 1}**')
            name = st.text_input('Set name' if i == 0 else f'Set {i + 1} name', value=previous.get('name', f'Reference set {i + 1}'))
            refs = st.multiselect(
                'Reference genes' if i == 0 else f'Reference genes for set {i + 1}',
                genes, default=[r for r in previous.get('references', []) if r in genes],
            )
            efficiency = st.checkbox(
                'I accept the near-100%, similar-efficiency assumption for ΔΔCq in this experiment'
                if i == 0 else f'I accept the ΔΔCq efficiency assumption for set {i + 1}',
                value=previous.get('efficiency_confirmed', False),
            )
            edited_sets.append({'id': previous.get('id'), 'name': name.strip(), 'references': refs, 'efficiency_confirmed': efficiency})
        st.caption('Combining genes uses mean Cq for ΔΔCq and geometric mean quantity for standard curves. Check assay suitability for every set.')
        extrapolation = st.checkbox('Allow explicitly labelled provisional extrapolation outside the standard curve',value=settings['allow_extrapolation'])
        if st.form_submit_button('Confirm methods and standards',type='primary'):
            if not edited.empty and ((~edited.Include.astype(bool))&edited.Reason.fillna('').str.strip().eq('')).any():
                st.error('Give a reason for every excluded standard level.')
            else:
                for reference in edited_sets:
                    if reference['id'] is None:
                        reference['id'] = str(uuid4())
                    if set_count > 1 and not reference['references']:
                        st.error('Select at least one gene for every reference set.')
                        st.stop()
                if set_count > 1 and not target_assays:
                    st.error('Select the target assays to compare across reference sets.')
                    st.stop()
                if set(target_assays).intersection(gene for reference in edited_sets for gene in reference['references']):
                    st.error('A target assay cannot also be selected as a reference for this comparison.')
                    st.stop()
                try:
                    validate_reference_sets(edited_sets)
                except ValueError as exc:
                    st.error(str(exc))
                    st.stop()
                primary = edited_sets[0]
                settings.update(
                    reference_sets=edited_sets, target_assays=target_assays, references=primary['references'], calibrators=calibrators,
                    efficiency_confirmed=primary['efficiency_confirmed'], allow_extrapolation=extrapolation,
                )
                apply({'settings':settings,'standards':records(edited)},3,4)
    if not standards.empty:
        curves, points = fit_curves(wells,standards)
        st.subheader('Curve diagnostics')
        st.dataframe(curves,hide_index=True,width='stretch')
        st.dataframe(points,hide_index=True,width='stretch')
        for index,curve in curves.iterrows():
            selected = points.copy()
            for c in ['Plate','Gene']:
                if c in selected and c in curve:
                    selected = selected.loc[selected[c]==curve[c]]
            try:
                st.plotly_chart(curve_figure(selected,curve),use_container_width=True,key=f'curve-{index}')
            except (KeyError,ValueError,StopIteration) as exc:
                st.caption(f'Curve graph unavailable: {exc}')
    with st.expander('Save these defaults as a named preset'):
        preset_name = st.text_input('Preset name')
        if st.button('Save preset', icon=':material/save:'):
            try:
                save_preset(preset_name,settings,run['graph'])
                st.success('Preset saved. Sample maps, references, calibrators and review approvals are not inherited by new experiments.')
            except ValueError as exc:
                st.error(str(exc))

elif stage == 4:
    need_wells()
    ready = all(str(s) in run['approvals'] for s in [0,1,2,3])
    st.write('Compare both methods at the biological-sample level. Missing requirements and range flags stay beside the results.')
    if not ready:
        st.warning('Confirm the column map, sample identities, well review and methods before calculating results.')
    if st.button('Calculate reviewed results',type='primary',key='practice_calculate',disabled=not ready):
        try:
            s = run['settings']
            calculated = analyze_reference_sets(frame('wells'), frame('standards'), s)
            output = {k:records(v) if isinstance(v,pd.DataFrame) else v for k,v in calculated.items()}
            output['analysisKey'] = analysis_key(run)
            apply({'results':output, 'engineVersion':'next-qpcr-2'},4)
        except ValueError as exc:
            st.error(str(exc))
    tables = result_tables()
    if tables:
        available_sets = {item['id']: item for item in reference_sets(run['settings'])}
        results_set = st.selectbox(
            'Reference set to review', list(available_sets),
            format_func=lambda identifier: available_sets[identifier]['name'],
        )
        reference_label = ', '.join(available_sets[results_set]['references']) or 'None selected'
        st.caption(f'Reference assays: {reference_label}')
        for title, name in [('Standard-curve results', 'standard_results'), ('ΔΔCq results', 'ddcq_results')]:
            st.subheader(title)
            table = rows_for_reference_set(tables.get(name, pd.DataFrame()), results_set)
            st.dataframe(table, hide_index=True, width='stretch')
            if not table.empty and 'Eligible' in table:
                st.caption(f'{int(table.Eligible.sum())} eligible sample–assay endpoints of {len(table)}. Counts are method-specific.')
        for name in ['issues', 'samples', 'quantities']:
            if name in tables:
                with st.expander(name.title()):
                    table = rows_for_reference_set(tables[name], results_set) if name == 'issues' else tables[name]
                    st.dataframe(table, hide_index=True, width='stretch')
        if st.button('Continue to graphs and statistics', key='practice_graphs'):
            apply({'graph':dict(run['graph'], referenceSetId=results_set)},5,5,approve=False)

elif stage == 5:
    tables = result_tables()
    if not tables:
        st.info('Calculate reviewed results first.')
        st.stop()
    st.caption('Select a point to inspect the sample and its wells.')
    spec = copy.deepcopy(run['graph'])
    available_sets = {item['id']: item for item in reference_sets(run['settings'])}
    set_ids = list(available_sets)
    filter_columns = st.columns(4)
    selected_set = filter_columns[0].selectbox(
        'Reference set', set_ids, format_func=lambda identifier: available_sets[identifier]['name'],
        index=set_ids.index(spec['referenceSetId']) if spec.get('referenceSetId') in set_ids else 0,
    )
    methods = {'Standard curve':'standard_results','ΔΔCq':'ddcq_results'}
    method_names = list(methods)
    method = filter_columns[1].selectbox('Analysis method', method_names, index=method_names.index(spec.get('method','Standard curve')))
    values = rows_for_reference_set(tables.get(methods[method], pd.DataFrame()), selected_set)
    if values.empty or 'Gene' not in values:
        st.info('This method has no results. Revisit its requirements and reference choices.')
        st.stop()
    genes = sorted(values.Gene.unique())
    gene = filter_columns[2].selectbox('Assay', genes, index=genes.index(spec['gene']) if spec.get('gene') in genes else 0)
    values = values[values.Gene.eq(gene)].copy()
    if 'Endpoint' in values:
        endpoints = list(values.Endpoint.unique())
        endpoint = filter_columns[3].selectbox('Endpoint', endpoints, index=endpoints.index(spec['endpoint']) if spec.get('endpoint') in endpoints else 0)
        values = values[values.Endpoint.eq(endpoint)]
    else:
        endpoint = 'Expression'
    groups = sorted(values.Group.fillna('').unique().tolist())
    defaults = graph_defaults(spec, method, gene, endpoint, groups)
    defaults['referenceSetId'] = selected_set
    if defaults != run['graph']:
        apply({'graph':defaults}, 5)
    spec = defaults
    if spec['ylabel'] != endpoint or spec['title'] != gene:
        st.caption(f'Custom labels are in use. Plotted endpoint: {method} · {gene} · {endpoint}.')

    view = dict(spec, method=method, gene=gene, endpoint=endpoint)
    set_label = available_sets[selected_set]['name']
    set_tag = reference_file_tag(available_sets[selected_set])
    try:
        fig, points, omitted = result_figure(values, view)
    except ValueError as exc:
        st.error(str(exc))
        st.stop()
    sample_ids = values['SampleId'].fillna('').astype(str).drop_duplicates().tolist()
    sample_rows = values.set_index(values['SampleId'].astype(str), drop=False)
    valid = points['SampleId'].fillna('').astype(str).tolist()
    if 'qpcr-selected-sample' not in st.session_state or st.session_state['qpcr-selected-sample'] not in sample_ids:
        st.session_state['qpcr-selected-sample'] = valid[0] if valid else sample_ids[0]

    chart_key = f"qpcr-sample-plot-{run['runId']}-{selected_set}-{method}-{gene}-{endpoint}"
    def select_chart_sample():
        selected_points = st.session_state.get(chart_key, {}).get('selection', {}).get('points', [])
        if selected_points:
            custom = selected_points[-1].get('customdata', [])
            if custom and str(custom[0]) in sample_ids:
                st.session_state['qpcr-selected-sample'] = str(custom[0])

    chosen_id = st.session_state['qpcr-selected-sample']
    highlight_selected_sample(fig, chosen_id, int(spec.get('point_size', 8)))

    graph_view = st.radio('Graph view', ['Plot', 'Data', 'Statistics'], horizontal=True,
                          label_visibility='collapsed', key='qpcr_graph_view')

    if graph_view == 'Plot':
        main_plot, inspector = st.columns([3.15, 1.15], gap='large')
        with main_plot:
            chart = st.plotly_chart(
                fig, use_container_width=True, theme=None, key=chart_key, on_select=select_chart_sample,
                selection_mode='points', config={'displayModeBar':False,'scrollZoom':False},
            )
            st.caption(f'{set_label} · {len(points)} biological-sample dots. Excluded, missing or withheld endpoints do not contribute.')
            if omitted:
                st.warning(f'{omitted} non-positive values cannot appear on a logarithmic axis. They remain in the data and statistical tests.')

            caption = f"{run['name']} · revision {run['revision']} · {set_label} · {method} · {gene} · {endpoint}"
            export_cols = st.columns(4)
            for col, fmt in zip(export_cols[:3], ['png','svg','pdf']):
                col.download_button(f'Download {fmt.upper()}', static_figure(values,view,fmt,caption), f'qpcr-{set_tag}-{gene}.{fmt}')
            csv_download('Graph data', points.assign(ReferenceSetId=selected_set, ReferenceSet=set_label), f'qpcr-graph-{set_tag}.csv')

        with inspector:
            st.markdown('<div class="qpcr-inspector-title">Selected sample</div>', unsafe_allow_html=True)
            chosen_id = st.selectbox(
                'Biological sample', sample_ids,
                index=sample_ids.index(st.session_state['qpcr-selected-sample']),
                format_func=lambda identifier: f"{identifier} · {str(sample_rows.loc[identifier]['Group']) if pd.notna(sample_rows.loc[identifier]['Group']) and str(sample_rows.loc[identifier]['Group']).strip() else 'Ungrouped'}",
                key='qpcr-selected-sample',
            )
            selected = sample_rows.loc[chosen_id]
            selected_group = selected.get('Group', '')
            if pd.isna(selected_group) or not str(selected_group).strip():
                selected_group = 'Ungrouped'
            is_eligible = bool(selected.get('Eligible', False))
            st.markdown(f'<div class="qpcr-sample-value">{escape(str(chosen_id))}</div>', unsafe_allow_html=True)
            st.markdown(
                f'<div class="qpcr-sample-meta">{escape(str(selected_group))} · {escape(gene)} · {escape(endpoint)}</div>',
                unsafe_allow_html=True,
            )
            value = selected.get('Value')
            if pd.notna(value):
                st.metric('Biological sample value', f'{float(value):.5g}', help='Calculated after technical wells are combined.')
            if is_eligible:
                st.success('Included in the plotted endpoint')
            else:
                st.warning(str(selected.get('Status') or 'Withheld from this endpoint'))
            if st.button('Review contributing wells →', width='stretch'):
                st.session_state.next_step = STEPS[2]
                st.rerun()

            st.markdown('<div class="qpcr-inspector-section">Technical wells</div>', unsafe_allow_html=True)
            well_rows = frame('wells')
            if not well_rows.empty:
                well_rows = well_rows[
                    well_rows.get('SampleId', pd.Series(index=well_rows.index,dtype=str)).fillna('').astype(str).eq(str(chosen_id))
                    & well_rows.get('Gene', pd.Series(index=well_rows.index,dtype=str)).fillna('').astype(str).eq(str(gene))
                ]
            if well_rows.empty:
                st.caption('No mapped technical wells were found for this sample and assay.')
            else:
                well_table = pd.DataFrame(index=well_rows.index)
                well_names = well_rows.get('Well', pd.Series('',index=well_rows.index)).fillna('').astype(str)
                plates = well_rows.get('Plate', pd.Series('',index=well_rows.index)).fillna('').astype(str)
                well_table['Well'] = [f'{plate} · {well}' if plate else well for plate, well in zip(plates, well_names)]
                cq_values = well_rows.get('OriginalCq', pd.Series('',index=well_rows.index))
                well_table['Cq'] = pd.to_numeric(cq_values,errors='coerce')
                if well_table['Cq'].isna().all():
                    well_table['Cq'] = cq_values.fillna('').astype(str)
                issue_values = well_rows.get('Issue',pd.Series('',index=well_rows.index)).fillna('').astype(str)
                reason_values = well_rows.get('Reason',pd.Series('',index=well_rows.index)).fillna('').astype(str)
                kept_values = well_rows.get('Keep',pd.Series(True,index=well_rows.index)).fillna(False).astype(bool)
                well_table['Review'] = [
                    ('Included' if not issue else f'Included · {issue}') if keep
                    else ('Excluded' + (f' · {reason}' if reason else f' · {issue}' if issue else ''))
                    for keep, issue, reason in zip(kept_values, issue_values, reason_values)
                ]
                st.dataframe(well_table, hide_index=True, width='stretch', height=min(220, 48 + 36 * len(well_table)))
                st.caption('Review labels include each well’s decision and reason. Original measurements remain in the full review table.')

            with st.expander('Plot settings'):
                with st.form(f'plot-{key}'):
                    title = st.text_input('Graph title', value=spec.get('title',gene))
                    ylabel = st.text_input('Y-axis label', value=spec.get('ylabel',endpoint))
                    scale = st.selectbox('Y-axis scale', ['Linear','Log'], index=['Linear','Log'].index(spec.get('scale','Linear')))
                    error = st.selectbox('Uncertainty', ['None','SD','SEM','95% CI'], index=['None','SD','SEM','95% CI'].index(spec.get('error','None')))
                    point_size = st.slider('Point size',4,16,int(spec.get('point_size',8)))
                    paired_lines = st.checkbox('Connect explicitly matched pairs', value=spec.get('paired',False))
                    order = st.multiselect('Group order',groups,default=spec.get('group_order',groups) if set(spec.get('group_order',groups))==set(groups) else groups)
                    width = st.number_input('Export width (px)',min_value=400,max_value=2400,value=int(spec.get('width',1000)),step=100)
                    height = st.number_input('Export height (px)',min_value=300,max_value=1800,value=int(spec.get('height',600)),step=100)
                    palette = {}
                    for index, group in enumerate(groups):
                        palette[group] = st.color_picker(f'{group or "Ungrouped"} colour',value=spec.get('palette',{}).get(group,PALETTE[index%len(PALETTE)]))
                    st.caption('PNG, SVG and PDF use these export dimensions. The on-screen graph stays sized for the review window.')
                    if st.form_submit_button('Apply graph settings'):
                        if set(order) != set(groups):
                            st.error('Include every group in the display order.')
                        else:
                            apply({'graph':dict(referenceSetId=selected_set,method=method,gene=gene,endpoint=endpoint,title=title,ylabel=ylabel,scale=scale,error=error,point_size=point_size,paired=paired_lines,group_order=order,width=width,height=height,palette=palette)},5)

    elif graph_view == 'Data':
        data_columns = [column for column in ('Label', 'SampleId', 'Group', 'Value', 'Eligible', 'Status') if column in values]
        st.caption('Reviewed biological-sample results for the selected assay and endpoint. Excluded and withheld samples remain listed with their review status.')
        st.dataframe(values[data_columns], hide_index=True, width='stretch',
                     column_config={'Value': st.column_config.NumberColumn('Biological sample value', format='%.5g'),
                                    'Eligible': st.column_config.CheckboxColumn('Included in graph')})
        with st.expander('Reference-gene review'):
            samples = tables.get('samples',pd.DataFrame())
            if not samples.empty:
                references = samples[samples.Gene.isin(available_sets[selected_set]['references'])]
                st.dataframe(references,hide_index=True,width='stretch')
                st.caption('Compare retained mean Cq and disagreement across groups. Stable reference expression needs experimental support; these summaries alone do not establish suitability.')
                if not references.empty:
                    reference = st.selectbox('Reference assay to plot', list(references.Gene.unique()))
                    ref_data = references[references.Gene.eq(reference)].copy()
                    ref_data['Value'] = ref_data['MeanCq']
                    ref_fig, _, _ = result_figure(ref_data, {'title':f'{reference} · reference Cq by group','ylabel':'Mean Cq','scale':'linear'})
                    st.plotly_chart(ref_fig,use_container_width=True,theme=None)

    else:
        st.subheader('Statistical comparisons')
        st.caption('Choose one endpoint and the complete comparison family before testing. A log axis changes the display only. For multigroup repeated-measures or two-factor designs, export to a suitable statistics application.')
        with st.form(f'stats-{key}'):
            saved_stats = run['statistics'] if (run['statistics'].get('referenceSetId', DEFAULT_REFERENCE_SET) == selected_set and all(run['statistics'].get(k)==v for k,v in [('method',method),('gene',gene),('endpoint',endpoint)])) else {}
            designs = ['Welch · two independent groups','Paired · two explicitly matched groups','One-way ANOVA · independent groups, one factor']
            test = st.selectbox('Study design', designs,index={'welch':0,'paired':1,'anova':2}.get(saved_stats.get('test'),0))
            choices = list(itertools.combinations([g for g in groups if g],2))
            saved_comparisons = [tuple(pair) for pair in saved_stats.get('comparisons',[]) if tuple(pair) in choices]
            comparisons = st.multiselect('Selected comparisons (one family)',choices,default=saved_comparisons or choices[:1],format_func=lambda x:f'{x[0]} vs {x[1]}')
            assumptions = st.checkbox('The biological samples and design meet this test’s assumptions',value=bool(saved_stats))
            st.caption('Welch: independent samples and approximately normal values. Paired: explicit matching and approximately normal within-pair differences. ANOVA: independent observations, approximately normal residuals and similar group variances. Review small samples carefully.')
            if st.form_submit_button('Run selected comparisons',type='primary'):
                if not assumptions or not comparisons:
                    st.error('Confirm the design and choose at least one comparison.')
                else:
                    try:
                        code = 'welch' if test.startswith('Welch') else 'paired' if test.startswith('Paired') else 'anova'
                        if code == 'paired' and len({group for pair in comparisons for group in pair}) > 2:
                            raise ValueError('Repeated-measures comparisons across more than two groups need a suitable external statistics application. Select one matched pair of groups here.')
                        omnibus, comparison_table = run_statistics(values,method=code,comparisons=comparisons,group_order=groups)
                        apply({'statistics':{'referenceSetId':selected_set,'method':method,'gene':gene,'endpoint':endpoint,'test':code,'comparisons':[list(p) for p in comparisons],'omnibus':omnibus,'table':records(comparison_table),'analysisKey':analysis_key(run)}},5)
                    except ValueError as exc:
                        st.error(str(exc))
        statistics = run['statistics']
        if statistics and statistics.get('referenceSetId', DEFAULT_REFERENCE_SET) == selected_set and all(statistics.get(k)==v for k,v in [('method',method),('gene',gene),('endpoint',endpoint)]):
            st.caption(f"{statistics['test'].title()} · {set_label} · {method} · {gene} · {endpoint}")
            if statistics['test'] == 'anova':
                omnibus = statistics['omnibus']
                st.write(f"Overall ANOVA: F = {omnibus.get('Statistic')}, global P = {omnibus.get('PValue')}. Selected comparisons below use the pooled residual variance.")
            table = pd.DataFrame(statistics['table'])
            raw = st.checkbox('Show clearly labelled unadjusted P values')
            display = table if raw else table.drop(columns=[c for c in table if c.lower() in ['p','pvalue','p_value','p_unadjusted','rawp']],errors='ignore')
            st.dataframe(display,hide_index=True,width='stretch',column_config={'PAdjustedHolm':st.column_config.NumberColumn('P (Holm adjusted)',format='%.4g'),'PValue':st.column_config.NumberColumn('P (unadjusted)',format='%.4g'),'EffectMeanDifference':st.column_config.NumberColumn('Mean difference',format='%.5g'),'CI95Lower':st.column_config.NumberColumn('95% CI lower',format='%.5g'),'CI95Upper':st.column_config.NumberColumn('95% CI upper',format='%.5g')})
            st.caption('Holm-adjusted P values account for all selected comparisons. Confidence intervals describe each individual effect and are not simultaneous intervals.')
else:
    st.write('Save a reopenable experiment with source copies, decisions, results and graph settings. Earlier saved revisions remain available.')
    with st.form(f'name-{key}'):
        name = st.text_input('Experiment name',value=run['name'])
        if st.form_submit_button('Apply name'):
            apply({'name':name.strip() or 'Untitled experiment'},6)
    left,right = st.columns(2)
    if left.button('Save experiment locally',type='primary'):
        try:
            path = save_run(run)
            st.success(f'Saved revision {run["revision"]}')
            st.code(str(path),language=None)
        except (ValueError,OSError) as exc:
            st.error(f'Could not save: {exc}')
    right.download_button('Download experiment package',encode_package(run),'qpcr-experiment.easylab.json','application/json')
    tables = result_tables()
    if tables:
        st.subheader('Reviewed results')
        if run['graph'].get('method'):
            try:
                report = analysis_report(run)
            except ValueError as exc:
                st.caption(str(exc))
            else:
                report_set = next(item for item in reference_sets(run['settings']) if item['id'] == run['graph'].get('referenceSetId', DEFAULT_REFERENCE_SET))
                st.download_button('Download selected-results PDF report', report, f'qpcr-report-{reference_file_tag(report_set)}.pdf', 'application/pdf', icon=':material/download:')
        table_format = st.radio('Sample table format',['CSV','TSV'],horizontal=True)
        detailed = st.checkbox('Include detailed wells, curves and review material',value=True)
        selected = {k:v for k,v in tables.items() if detailed or k in ['standard_results','ddcq_results']}
        if detailed:
            selected['Reviewed wells'] = frame('wells')
            selected['Standards'] = frame('standards')
        saved_statistics = run['statistics']
        statistics_table = pd.DataFrame(saved_statistics.get('table', []))
        if not statistics_table.empty:
            stat_set_id = saved_statistics.get('referenceSetId', DEFAULT_REFERENCE_SET)
            statistics_table = statistics_table.assign(
                ReferenceSetId=stat_set_id,
                AnalysisMethod=saved_statistics.get('method'),
                Gene=saved_statistics.get('gene'),
                Endpoint=saved_statistics.get('endpoint'),
            )
        selected['Statistics'] = statistics_table
        workbook_style = st.radio('Excel layout',['Assay-by-assay manual review','Detailed result tables'],horizontal=True)
        workbook_filename = 'qpcr-review-all-sets.xlsx'
        if workbook_style == 'Assay-by-assay manual review':
            from qpcr_review_export import cyc1_review_workbook
            available_sets = {item['id']: item for item in reference_sets(run['settings'])}
            workbook_set = st.selectbox(
                'Reference set for the review workbook', list(available_sets),
                format_func=lambda identifier: available_sets[identifier]['name'],
            )
            workbook_settings = dict(
                run['settings'], references=available_sets[workbook_set]['references'],
                reference_set_name=available_sets[workbook_set]['name'],
            )
            workbook_tables = {
                name: rows_for_reference_set(table, workbook_set)
                if name in {'standard_results', 'ddcq_results', 'issues'} else table
                for name, table in tables.items()
            }
            workbook = cyc1_review_workbook(frame('wells'),frame('standards'),workbook_tables,workbook_settings)
            workbook_filename = f'qpcr-review-{reference_file_tag(available_sets[workbook_set])}.xlsx'
            st.caption('Editable assay sheets and a compact normalised sheet. Original source values remain below each review table. Excel edits do not change the saved app experiment. Open the experiment package to continue here. To bring spreadsheet edits back, export a reviewed flat well table and confirm its mappings again.')
        else:
            workbook = excel_results(selected,dict(run['settings'],statistics=run['statistics'],graph=run['graph'],revision=run['revision'],runId=run['runId']))
        st.download_button('Download Excel review workbook',workbook,workbook_filename,'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet',icon=':material/download:')
        for name,table in selected.items():
            if not table.empty:
                csv_download(f'Download {name.replace("_"," ")}',table,f'{name}.{table_format.lower()}',sep=',' if table_format=='CSV' else '\t')
    else:
        st.info('You can save work in progress. Calculate reviewed results to enable result exports.')
    st.caption('The package checksum checks file integrity. Original imported files remain unchanged; their copies are included in the package. Portable packages may contain sample identities.')

if working_draft_enabled():
    draft_text = st.session_state.get(f'{key}_pasted_table', '')
    if st.session_state.get('draft_offer'):
        st.html(draft_offer_receipt(st.session_state.get('draft_offer_baseline', '')))
    elif st.session_state.get('draft_write_blocked'):
        st.html(draft_error_receipt('write-blocked'))
    else:
        try:
            save_working_draft(run, draft_text)
        except (ValueError, OSError) as exc:
            st.html(draft_error_receipt('save-failed'))
            st.warning(f'Working draft could not be updated: {exc}')
        else:
            st.html(draft_commit_receipt(draft_text, run['runId'], run['revision']))
