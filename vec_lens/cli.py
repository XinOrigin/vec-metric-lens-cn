'''CLI entrypoint for vec-metric-lens-cn (`vec-lens explain`).'''

from __future__ import annotations

import argparse
import json
from collections.abc import Sequence
from pathlib import Path

from .attribution import explain_celltype_logo, explain_gene_de
from .biology import check_biology_sanity
from .bootstrap import bootstrap_diagnostics
from .report import render_html_report
from .scoring import load_h5ad_bundle, run_veckit_score


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog='vec-lens', description='Bilingual VEC score attribution & diagnostics')
    sub = p.add_subparsers(dest='command', required=True)

    ex = sub.add_parser('explain', help='Explain metric drivers, bootstrap CIs, and biological sanity')
    ex.add_argument('--task', required=True, choices=['T1', 'T2', 'T3', 't1', 't2', 't3'])
    ex.add_argument('--input', required=True, type=Path, help='Predicted .h5ad path')
    ex.add_argument('--target', required=True, type=Path, help='Local pseudo-target .h5ad path')
    ex.add_argument(
        '--reference',
        required=True,
        type=Path,
        help='Reference/WT .h5ad path; required because DE deltas are relative to this file',
    )
    ex.add_argument('--obs-key', default='celltype', help='obs column for cell-type attribution')
    ex.add_argument('--markers', type=Path, default=None, help='JSON file with {"up": [...], "down": [...]}')
    ex.add_argument('--n-boot', type=int, default=50, help='Bootstrap resamples (default: 50)')
    ex.add_argument('--seed', type=int, default=0)
    ex.add_argument('--allow-reorder', action='store_true')
    ex.add_argument('--setting', default='heart')
    ex.add_argument('--with-veckit', action='store_true', help='Also run veckit.score() panel')
    ex.add_argument('--veckit-dir', type=Path, default=None, help='Path to local veckit checkout')
    ex.add_argument('--out-dir', type=Path, default=None, help='Directory to write lens_report.json & .html')
    ex.add_argument('--ai-synthesize', action='store_true', help='Also run vec-toolkit biological attribution synthesis')
    ex.add_argument('--ai-offline', action='store_true', help='Use deterministic offline synthesis (no API calls)')
    ex.add_argument('--ai-out-dir', type=Path, default=None, help='Directory for developmental_bio_report.{json,md,html}')
    ex.add_argument('--ai-spatial', type=Path, default=None, help='Optional spatial_qc.json path')
    ex.add_argument('--ai-preflight', type=Path, default=None, help='Optional preflight.json path')
    ex.add_argument('--ai-panel', type=Path, default=None, help='Optional panel_audit.json path')
    ex.add_argument('--ai-figures', nargs='*', type=Path, default=None, help='Optional PNG diagnostic figures')
    ex.add_argument('--ai-evidence-dir', type=Path, default=None, help='Optional Agent Track evidence directory')
    ex.add_argument('--allow-vision-upload', action='store_true', help='Consent to sending sanitized PNGs to Step-5')
    return p


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    if args.command != 'explain':
        return 2

    task = args.task.upper()
    bundle = load_h5ad_bundle(
        args.input,
        args.target,
        args.reference,
        obs_key=args.obs_key,
        allow_reorder=args.allow_reorder,
    )

    payload = {
        'task': task,
        'gene_de': explain_gene_de(bundle.X_pred, bundle.X_tgt, bundle.X_ref, bundle.genes),
        'celltype_logo': explain_celltype_logo(
            bundle.X_pred,
            bundle.X_tgt,
            bundle.ct_pred,
            bundle.ct_tgt,
            C_pred=bundle.C_pred,
            C_tgt=bundle.C_tgt,
        ),
        'bootstrap': bootstrap_diagnostics(
            bundle.X_pred,
            bundle.X_tgt,
            bundle.X_ref,
            C_pred=bundle.C_pred,
            C_tgt=bundle.C_tgt,
            n_boot=args.n_boot,
            seed=args.seed,
        ),
        'biology': check_biology_sanity(
            bundle.X_pred,
            bundle.X_tgt,
            bundle.X_ref,
            bundle.genes,
            bundle.ct_pred,
            bundle.ct_tgt,
            celltype_defaulted=bundle.celltype_defaulted,
            markers_path=args.markers,
        ),
        'veckit': (
            run_veckit_score(
                task,
                args.input,
                args.target,
                reference_path=args.reference,
                setting=args.setting,
                seed=args.seed,
                allow_reorder=args.allow_reorder,
                veckit_dir=args.veckit_dir,
            )
            if args.with_veckit
            else None
        ),
    }

    if args.out_dir is not None:
        args.out_dir.mkdir(parents=True, exist_ok=True)
        (args.out_dir / 'lens_report.json').write_text(
            json.dumps(payload, ensure_ascii=False, indent=2) + '\n', encoding='utf-8'
        )
        (args.out_dir / 'lens_report.html').write_text(
            render_html_report(payload), encoding='utf-8'
        )
    elif not args.ai_synthesize:
        print(json.dumps(payload, ensure_ascii=False, indent=2))

    if args.ai_synthesize:
        import sys
        try:
            from vec_toolkit.bio_agent import (
                BioAgent,
                load_figures,
                load_sources,
                write_report,
            )
        except ImportError:
            print('vec-lens --ai-synthesize requires vec-toolkit installed.', file=sys.stderr)
            return 2
        sources = load_sources(
            preflight=args.ai_preflight,
            spatial=args.ai_spatial,
            panel=args.ai_panel,
            lens=payload,
        )
        figs = load_figures(args.ai_figures)
        agent = BioAgent(offline=args.ai_offline, allow_vision_upload=args.allow_vision_upload)
        bio_rep = agent.run(sources, task=task, figures=figs, evidence_dir=args.ai_evidence_dir)
        bio_dir = args.ai_out_dir or (args.out_dir / 'bio_report' if args.out_dir else Path('bio_report'))
        write_report(bio_rep, bio_dir)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
