"""Chapter-restricted retrosynthesis entry points (additive module).

This module adds course-chapter template restriction on top of the original
engine WITHOUT modifying retro_engine.py / route_planner.py:

- Single-step: wraps SimpRetro4Learn chapter_single_step.CurriculumSingleStepPredictor
  and converts its output into the retro-agent single-step result shape.
- Multi-step: builds a "chapter view" directory (filtered reaction_template.json
  + template_condition.json + required stock DB files), then calls the ORIGINAL
  route_planner.plan_retrosynthesis with base_dir pointing at that view.

Chapter filter semantics follow CurriculumSingleStepPredictor: a template is
included iff its intro_chapter is one of the explicitly selected chapters.
"""

import json
import shutil
import sys
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from .route_planner import plan_retrosynthesis

# retro-agent/engine -> retro-agent -> Retro_Learn_Revision -> SimpRetro4Learn
ENGINE_ROOT = Path(__file__).resolve().parent.parent.parent / "SimpRetro4Learn"
CHAPTER_DIR = ENGINE_ROOT / "chapter_single_step"
CHAPTER_DATASET = CHAPTER_DIR / "data" / "library_1270_chapter_templates.json"
CHAPTER_STOCK = CHAPTER_DIR / "data" / "emol_under_4_carbons.txt"

# Generated chapter views live inside retro-agent (cached, safe to delete)
VIEW_ROOT = Path(__file__).resolve().parent.parent / "chapter_views"

DEFAULT_WEIGHTS = (0.1, 0.2, 0.5, 0.0)


def _load_chapter_dataset():
    if not CHAPTER_DATASET.exists():
        raise FileNotFoundError(f"Chapter template dataset not found: {CHAPTER_DATASET}")
    dataset = json.loads(CHAPTER_DATASET.read_text(encoding="utf-8"))
    if dataset.get("library_version") != "library_1270":
        raise ValueError("chapter_engine requires the library_1270 dataset")
    return dataset


def chapter_view_dir(chapters, engine_root=None):
    """Build (or reuse) a chapter-restricted engine view directory.

    The view contains reaction_template.json / template_condition.json filtered
    to the selected chapters, so the original engine can run against it via
    base_dir=<view>. Returns the view directory Path.
    """
    engine_root = Path(engine_root) if engine_root else ENGINE_ROOT
    chapters = tuple(sorted({int(c) for c in chapters}))
    key = "_".join(map(str, chapters))
    view_dir = VIEW_ROOT / f"ch_{key}"

    marker = view_dir / "view_meta.json"
    if marker.exists():
        try:
            meta = json.loads(marker.read_text(encoding="utf-8"))
            if meta.get("chapters") == list(chapters):
                return view_dir
        except Exception:
            pass

    dataset = _load_chapter_dataset()
    records = [r for r in dataset["templates"] if int(r["intro_chapter"]) in chapters]
    if not records:
        raise ValueError(f"No templates found for chapter(s): {list(chapters)}")

    templates = [r["template"] for r in records]

    # Conditions: prefer chapter dataset's curated conditions; fall back to the
    # engine's template_condition.json when the dataset entry is empty.
    fallback = {}
    cond_path = engine_root / "template_condition.json"
    if cond_path.exists():
        fallback = json.loads(cond_path.read_text(encoding="utf-8"))
    conditions = {}
    for r in records:
        cond = (r.get("conditions") or "").strip()
        if cond:
            conditions[r["template"]] = [cond]
        elif r["template"] in fallback:
            conditions[r["template"]] = fallback[r["template"]]

    view_dir.mkdir(parents=True, exist_ok=True)
    (view_dir / "reaction_template.json").write_text(
        json.dumps(templates, ensure_ascii=False), encoding="utf-8"
    )
    (view_dir / "template_condition.json").write_text(
        json.dumps(conditions, ensure_ascii=False), encoding="utf-8"
    )
    marker.write_text(
        json.dumps({
            "chapters": list(chapters),
            "unique_templates": len(templates),
            "source": str(CHAPTER_DATASET),
        }, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    return view_dir


def ensure_stock_file(view_dir, database_name, engine_root=None):
    """Copy the requested stock DB into the view dir (engine loads base_dir/<db>.txt).

    emol_under_0_carbons / unrestricted need no file (empty stock set).
    """
    if database_name in (None, "emol_under_0_carbons", "unrestricted"):
        return
    engine_root = Path(engine_root) if engine_root else ENGINE_ROOT
    src = engine_root / f"{database_name}.txt"
    dst = Path(view_dir) / f"{database_name}.txt"
    if not src.exists():
        raise FileNotFoundError(f"Stock database not found: {src}")
    if not dst.exists() or src.stat().st_mtime > dst.stat().st_mtime:
        shutil.copy2(str(src), str(dst))


def run_chapter_single_step(smiles, chapters, top_k=5, weights=None):
    """Chapter-restricted single-step prediction in retro-agent result shape."""
    if str(CHAPTER_DIR) not in sys.path:
        sys.path.insert(0, str(CHAPTER_DIR))
    from predict import CurriculumSingleStepPredictor

    kwargs = {}
    if weights:
        kwargs["weights"] = weights
    predictor = CurriculumSingleStepPredictor(chapters=chapters, **kwargs)
    raw = predictor.predict(smiles, top_k=top_k)

    target_mol = Chem.MolFromSmiles(smiles)
    target_mw = rdMolDescriptors.CalcExactMolWt(target_mol) if target_mol else None
    inventory = predictor.inventory  # canonical SMILES set of the stock DB

    routes = []
    for pred in raw.get("predictions", []):
        reactants = []
        for smi in pred.get("reactants", []):
            r_mol = Chem.MolFromSmiles(smi)
            r_mw = rdMolDescriptors.CalcExactMolWt(r_mol) if r_mol else None
            reactants.append({
                "smiles": smi,
                "molecular_weight": round(r_mw, 2) if r_mw else None,
                "in_stock": smi in inventory,
            })
        evidence = pred.get("evidence", [])
        best_evidence = evidence[0] if evidence else {}
        conditions_str = best_evidence.get("conditions", "")
        condition_list = [conditions_str] if conditions_str else []
        routes.append({
            "route_rank": pred.get("rank", len(routes) + 1),
            "score": round(pred.get("best_score", 0.0), 4),
            "reaction_template": best_evidence.get("template_smarts", ""),
            "reaction_condition": condition_list,
            "all_reactants_in_stock": all(r["in_stock"] for r in reactants),
            "reactants": reactants,
        })

    data = {
        "target_molecule": {
            "smiles": smiles,
            "molecular_weight": round(target_mw, 2) if target_mw else None,
            "in_stock": smiles in inventory,
        },
        "retrosynthesis_routes": routes,
        "mode": "single_step",
    }
    return {
        "status": "success",
        "message": f"Chapter-restricted retrosynthesis completed. {len(routes)} route(s).",
        "data": data,
    }


def plan_chapter_retrosynthesis(smiles, chapters, steps=3, database_name=None,
                                weights=None, preferred_reactants=None,
                                beam_width=8, per_step_top_k=3, engine_root=None):
    """Chapter-restricted multi-step beam search.

    Runs the ORIGINAL route_planner.plan_retrosynthesis against a filtered
    chapter view directory, so every expansion step only uses templates whose
    intro_chapter is in the selected chapters.
    """
    engine_root = Path(engine_root) if engine_root else ENGINE_ROOT
    view_dir = chapter_view_dir(chapters, engine_root=engine_root)
    ensure_stock_file(view_dir, database_name, engine_root=engine_root)
    return plan_retrosynthesis(
        smiles=smiles,
        steps=steps,
        database_name=database_name,
        weights=list(weights) if weights else None,
        preferred_reactants=preferred_reactants,
        base_dir=str(view_dir),
        beam_width=beam_width,
        per_step_top_k=per_step_top_k,
    )
