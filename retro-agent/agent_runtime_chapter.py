"""Chapter-aware agent runtime (additive subclass).

ChapterRetrosynthesisAgent extends the ORIGINAL RetrosynthesisAgent without
modifying agent_runtime.py:

- chapters=None / empty (frontend "All")  -> delegates 100% to the original
  RetrosynthesisAgent.run(): Scenarios A/B/C behave exactly as before.
- chapters=[...] (specific chapters)      -> chapter-restricted flow:
    * single-step requests  -> engine.chapter_engine.run_chapter_single_step
      (CurriculumSingleStepPredictor, chapter evidence preserved)
    * multi-step requests   -> engine.chapter_engine.plan_chapter_retrosynthesis
      (original beam search running on a chapter-filtered template view, so
      every expansion step is chapter-restricted)

Post-processing (reaction-type assignment, visualization, explanation, caching)
reuses the parent class logic. One deliberate difference: when chapters are
selected, the LLM route supplement is DISABLED — multi-step results show only
chapter-restricted engine routes (user decision 2026-09-09).
"""

import json
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

from agent_runtime import CACHE_ROOT, PROJECT_ROOT, RetrosynthesisAgent
from engine.chapter_engine import plan_chapter_retrosynthesis, run_chapter_single_step


class ChapterRetrosynthesisAgent(RetrosynthesisAgent):
    """RetrosynthesisAgent with optional course-chapter template restriction."""

    def run(self, user_message: str, guided_route: Optional[dict] = None,
            chapters: Optional[List[int]] = None) -> Dict[str, Any]:
        # No chapter restriction -> original behavior, untouched code path.
        if not chapters:
            return super().run(user_message, guided_route=guided_route)

        chapters = sorted({int(c) for c in chapters})

        parsed_request = self.parse_user_request(user_message)
        output_dir = self._prepare_output_dir()
        (output_dir / "parsed_request.json").write_text(
            json.dumps(parsed_request.model_dump(), indent=2, ensure_ascii=False),
            encoding="utf-8",
        )

        try:
            resolved_request = self.resolve_request(parsed_request)
        except ValueError as exc:
            clarification = {
                "status": "needs_clarification",
                "message": str(exc),
                "reply_markdown": str(exc),
                "parsed_request": parsed_request.model_dump(),
                "output_dir": str(output_dir),
            }
            (output_dir / "agent_result.json").write_text(
                json.dumps(clarification, indent=2, ensure_ascii=False),
                encoding="utf-8",
            )
            return clarification

        (output_dir / "resolved_request.json").write_text(
            json.dumps(resolved_request.model_dump(), indent=2, ensure_ascii=False),
            encoding="utf-8",
        )

        # ── Cache (chapter-aware key) ──
        cache_key = self._chapter_cache_key(resolved_request, chapters)
        cached = self._load_cache(cache_key)
        if cached is not None:
            for fname in ("planning_result.json", "route_view.html", "agent_reply.md"):
                src = CACHE_ROOT / cache_key / fname
                if src.exists():
                    shutil.copy2(str(src), str(output_dir / fname))
            cached["output_dir"] = str(output_dir)
            cached["cached"] = True
            cached["parsed_request"] = parsed_request.model_dump()
            cached["resolved_request"] = resolved_request.model_dump()
            if cached.get("viz_html"):
                viz_new = output_dir / "route_view.html"
                cached["viz_html"] = str(viz_new) if viz_new.exists() else None
            (output_dir / "agent_result.json").write_text(
                json.dumps(cached, indent=2, ensure_ascii=False),
                encoding="utf-8",
            )
            return cached

        # ── Chapter-restricted engine dispatch ──
        preferred = resolved_request.preferred_reactants
        if resolved_request.step_count == 1:
            planning_result = run_chapter_single_step(
                smiles=resolved_request.target_smiles,
                chapters=chapters,
                top_k=resolved_request.top_k,
                weights=resolved_request.weights,
            )
        else:
            if preferred:
                # Scenario C: direct beam search with default 5 steps
                target_steps = resolved_request.step_count if resolved_request.step_count > 1 else 5
            else:
                target_steps = resolved_request.step_count
            planning_result = plan_chapter_retrosynthesis(
                smiles=resolved_request.target_smiles,
                chapters=chapters,
                steps=target_steps,
                database_name=resolved_request.database,
                weights=resolved_request.weights,
                preferred_reactants=preferred,
                beam_width=8,
                per_step_top_k=3,
            )

        # ── Post-processing ──
        self._assign_reaction_types(planning_result)

        # Chapter-restricted mode: NO LLM route supplement — multi-step results
        # show chapter-restricted engine routes only (user decision 2026-09-09).
        # guided_route is intentionally ignored here as well.
        if self._is_multi_step_scenario(resolved_request):
            data = planning_result.setdefault("data", {})
            existing = data.get("all_routes", [])
            for r in existing:
                r.setdefault("source", "simpretro")
            planning_result["message"] = (
                f"Chapter-restricted engine found {len(existing)} route(s). "
                "LLM route supplement is disabled when chapters are selected."
            )

        (output_dir / "planning_result.json").write_text(
            json.dumps(planning_result, indent=2, ensure_ascii=False),
            encoding="utf-8",
        )

        viz_html_path = output_dir / "route_view.html"
        try:
            subprocess.run(
                [sys.executable, str(PROJECT_ROOT / "visualize.py"),
                 str(output_dir / "planning_result.json"),
                 "-o", str(viz_html_path),
                 "--lang", resolved_request.language],
                check=True, capture_output=True,
                cwd=str(PROJECT_ROOT),
            )
        except Exception:
            viz_html_path = None

        explanation = self.explain_results(user_message, resolved_request, planning_result)
        (output_dir / "agent_reply.md").write_text(explanation, encoding="utf-8")

        result = {
            "status": "success",
            "message": "Agent run completed.",
            "reply_markdown": explanation,
            "parsed_request": parsed_request.model_dump(),
            "resolved_request": resolved_request.model_dump(),
            "planning_result": planning_result,
            "output_dir": str(output_dir),
            "viz_html": str(viz_html_path) if viz_html_path and viz_html_path.exists() else None,
            "cached": False,
        }
        (output_dir / "agent_result.json").write_text(
            json.dumps(result, indent=2, ensure_ascii=False),
            encoding="utf-8",
        )

        self._save_cache(cache_key, output_dir)
        return result

    # ── Chapter-aware cache key ──

    @staticmethod
    def _chapter_cache_key(resolved_request, chapters: List[int]) -> str:
        """Same recipe as the original _cache_key, plus a readable chapter segment."""
        from hashlib import md5
        smiles = resolved_request.target_smiles
        step = resolved_request.step_count
        db = resolved_request.database or "default"
        preferred = sorted(resolved_request.preferred_reactants)
        chapters_part = ",".join(map(str, sorted(chapters)))
        raw = f"{smiles}|{step}|{db}|{','.join(preferred)}|{chapters_part}"
        digest = md5(raw.encode()).hexdigest()[:8]
        safe_smiles = re.sub(r'[\\/:*?"<>|\s]', '_', smiles)[:40]
        chapter_tag = "ch" + "-".join(map(str, sorted(chapters)))
        return f"{safe_smiles}_{step}step_{db}_{chapter_tag}_{digest}"
