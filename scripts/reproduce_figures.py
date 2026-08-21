#!/usr/bin/env python3
"""Rebuild frozen active figures from repository-local source data."""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PYTHON = sys.executable
ACTIVE = (1, 2, 3, 4, 5, 6, 7, 8, 9)


@dataclass(frozen=True)
class FigureJob:
    commands: tuple[tuple[str, ...], ...]
    products: tuple[tuple[Path, Path], ...]


def figure_dir(number: int) -> Path:
    return ROOT / "analysis" / "figures" / f"Figure{number:02d}"


def jobs() -> dict[int, FigureJob]:
    f1 = figure_dir(1)
    f2 = figure_dir(2)
    f3 = figure_dir(3)
    f4 = figure_dir(4)
    f5 = figure_dir(5)
    f6 = figure_dir(6)
    f7 = figure_dir(7)
    f8 = figure_dir(8)
    f9 = figure_dir(9)
    return {
        1: FigureJob(
            ((PYTHON, str(f1 / "scripts/render_figure1_v05_editorial_panel_a.py")),),
            ((f1 / "outputs/Figure1_phylogenomic_MCR_landscape_v05_editorial_panel_a.pdf", ROOT / "figures/main/Figure01.pdf"),),
        ),
        2: FigureJob(
            (
                ("Rscript", str(f2 / "scripts/207_render_Figure2_pangenome_refined_v03.R"), str(f2)),
                (PYTHON, str(f2 / "scripts/208_validate_Figure2_refined_v03.py")),
            ),
            ((f2 / "outputs/Figure2_pangenome_refined_v03.pdf", ROOT / "figures/main/Figure02.pdf"),),
        ),
        3: FigureJob(
            ((PYTHON, str(f3 / "scripts/318_render_Figure3_HypA_recruitment_v03_editorial.py"), "--project-dir", str(f3)),),
            ((f3 / "outputs/Figure3_HypA_recruitment_and_MCRII_locus_remodelling_v03_editorial.pdf", ROOT / "figures/main/Figure03.pdf"),),
        ),
        4: FigureJob(
            ((PYTHON, str(f4 / "scripts/235_assemble_Figure4_v03_editorial.py"), "--project-dir", str(f4)),),
            ((f4 / "outputs/Figure4_HypA_structural_divergence_v03_editorial.pdf", ROOT / "figures/main/Figure04.pdf"),),
        ),
        5: FigureJob(
            ((PYTHON, str(f5 / "scripts/248_assemble_Figure5_v02_editorial.py"), "--project-dir", str(f5)),),
            ((f5 / "outputs/Figure5_McrA_PTM_C452A_validation_v02_editorial.pdf", ROOT / "figures/main/Figure05.pdf"),),
        ),
        6: FigureJob(
            ((PYTHON, str(f6 / "scripts/261_assemble_Figure6_v04_editorial.py")),),
            ((f6 / "outputs/Figure6_MCR_pocket_channel_states_v04_editorial.pdf", ROOT / "figures/main/Figure06.pdf"),),
        ),
        7: FigureJob(
            (
                (PYTHON, str(f7 / "scripts/assemble_figure7_refined_v02.py")),
                (PYTHON, str(f7 / "scripts/validate_figure7_refined_v02.py")),
            ),
            ((f7 / "outputs/Figure7_3NOP_structure_dependent_accommodation_v02.pdf", ROOT / "figures/main/Figure07.pdf"),),
        ),
        8: FigureJob(
            (
                (PYTHON, str(f8 / "scripts/prepare_figure8_200ns_v01.py")),
                (PYTHON, str(f8 / "scripts/assemble_figure8_200ns_v01.py")),
                (PYTHON, str(f8 / "scripts/validate_figure8_200ns_v01.py")),
            ),
            (
                (f8 / "outputs/Figure8_same_3NOP_cross_MCR_dynamics_200ns_v01.pdf", ROOT / "figures/main/Figure08.pdf"),
                (f8 / "outputs/ExtendedData8_MD_200ns_contacts_convergence_QA_v01.pdf", ROOT / "figures/extended_data/ExtendedData08.pdf"),
            ),
        ),
        9: FigureJob(
            ((PYTHON, str(f9 / "scripts/render_figure9_and_extended_data.py"), "--project-dir", str(f9)),),
            (
                (f9 / "outputs/Figure9_3NOP_broad_MCR_state_response_in_vivo_v01.pdf", ROOT / "figures/main/Figure09.pdf"),
                (f9 / "outputs/ExtendedData11_Pitta_recruitment_estimability_and_model_QA_v01.pdf", ROOT / "figures/extended_data/ExtendedData11.pdf"),
                (f9 / "outputs/ExtendedData12_Pitta_fine_MCR_state_identifiability_v01.pdf", ROOT / "figures/extended_data/ExtendedData12.pdf"),
            ),
        ),
    }


def parse_selection(value: str) -> list[int]:
    if value.strip().lower() == "all":
        return list(ACTIVE)
    selected: list[int] = []
    for token in value.split(","):
        try:
            number = int(token.strip().removeprefix("Figure").removeprefix("figure"))
        except ValueError as exc:
            raise argparse.ArgumentTypeError(f"Invalid figure identifier: {token}") from exc
        if number not in ACTIVE:
            raise argparse.ArgumentTypeError(f"Figure {number} is not an active reproducible asset")
        if number not in selected:
            selected.append(number)
    return selected


def command_available(command: str) -> bool:
    return Path(command).is_file() if "/" in command else shutil.which(command) is not None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures", default="all", help="Comma-separated numbers or 'all'")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--keep-going", action="store_true")
    args = parser.parse_args()
    selected = parse_selection(args.figures)
    registry = jobs()

    env = os.environ.copy()
    cache = ROOT / ".cache" / "matplotlib"
    cache.mkdir(parents=True, exist_ok=True)
    env.setdefault("MPLCONFIGDIR", str(cache))

    failures: list[str] = []
    for number in selected:
        job = registry[number]
        print(f"[Figure {number}]", flush=True)
        for command in job.commands:
            print("  $ " + " ".join(command), flush=True)
            if args.dry_run:
                continue
            if not command_available(command[0]):
                message = f"Figure {number}: executable not found: {command[0]}"
                failures.append(message)
                print(f"  ERROR: {message}", file=sys.stderr)
                break
            try:
                subprocess.run(command, cwd=ROOT, env=env, check=True)
            except subprocess.CalledProcessError as exc:
                failures.append(f"Figure {number}: command failed with exit code {exc.returncode}")
                break
        if failures and not args.keep_going and not args.dry_run:
            break
        if args.dry_run:
            continue
        if failures and failures[-1].startswith(f"Figure {number}:"):
            continue
        for source, destination in job.products:
            if not source.is_file():
                failures.append(f"Figure {number}: expected output missing: {source}")
                continue
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, destination)
            print(f"  -> {destination.relative_to(ROOT)}", flush=True)

    if failures:
        print("\nFailures:", file=sys.stderr)
        for failure in failures:
            print(f"- {failure}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
