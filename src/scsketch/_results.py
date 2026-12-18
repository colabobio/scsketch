"""Results display helpers for ScSketch.

Functions in this module take analysis results plus the widget references
they need and build/wire the interactive results panels.  They contain no
stateful class logic — all state is passed in explicitly.
"""

from __future__ import annotations

import asyncio
import logging
from html import escape
from typing import Callable, Optional

import ipywidgets as ipyw
import numpy as np
import pandas as pd
from anndata import AnnData
from ipywidgets import HTML as _HTML
from ipywidgets import Layout, VBox

from ._api import fetch_gene_description, fetch_pathway_svg, fetch_pathways
from ._scores import discovery_scores
from .widgets import (
    CorrelationTable,
    GeneProjectionPlot,
    GeneViolinPlot,
    InteractiveSVG,
    PathwayTable,
)

logger = logging.getLogger(__name__)


def _format_gene_description(gene: str, description: Optional[dict]) -> str:
    """Return compact HTML for a clicked gene's MyGene.info annotation."""
    safe_gene = escape(gene)
    base_style = (
        "border:1px solid #ddd;border-radius:6px;padding:8px;margin-bottom:8px;"
        "background:#fafafa;color:#222;font:12px sans-serif;line-height:1.35;"
    )
    summary_style = "margin-top:6px;max-height:180px;overflow-y:auto;padding-right:4px;"
    if not description:
        return (
            f'<div style="{base_style}">'
            f"<b>{safe_gene}</b><br>"
            '<span style="color:#666;">No MyGene.info description available.</span>'
            "</div>"
        )

    symbol = escape(str(description.get("symbol") or gene))
    name = escape(str(description.get("name") or ""))
    summary = str(description.get("summary") or "").strip()
    safe_summary = escape(summary)

    entrez = description.get("entrezgene")
    ensembl = description.get("ensembl")
    ensembl_gene = ""
    if isinstance(ensembl, dict):
        ensembl_gene = ensembl.get("gene") or ""
    elif isinstance(ensembl, list) and ensembl and isinstance(ensembl[0], dict):
        ensembl_gene = ensembl[0].get("gene") or ""

    ids = []
    if entrez:
        ids.append(f"Entrez: {escape(str(entrez))}")
    if ensembl_gene:
        ids.append(f"Ensembl: {escape(str(ensembl_gene))}")
    id_line = (
        f'<div style="color:#666;margin-top:4px;">{" | ".join(ids)}</div>'
        if ids else ""
    )

    source_id = escape(str(description.get("_id") or ""))
    source_link = (
        f'<a href="https://mygene.info/v3/gene/{source_id}" target="_blank" '
        'style="color:#555;">MyGene.info</a>'
        if source_id else "MyGene.info"
    )
    name_suffix = f" - {name}" if name else ""

    return (
        f'<div style="{base_style}">'
        f"<div><b>{symbol}</b>{name_suffix}</div>"
        f"{id_line}"
        f'<div style="{summary_style}">{safe_summary or "No summary available."}</div>'
        f'<div style="color:#666;margin-top:6px;">Source: {source_link}</div>'
        "</div>"
    )


def _fetch_gene_description_for_display(
    gene: str,
    *,
    species: str | int,
    display_gene: str,
) -> Optional[dict]:
    """Fetch annotation by internal gene id, then by readable display name."""
    description = fetch_gene_description(gene, species=species)
    if description is not None or not display_gene or display_gene == gene:
        return description
    return fetch_gene_description(display_gene, species=species)


def _wire_gene_details(
    *,
    table: CorrelationTable,
    results: VBox,
    diagram: VBox,
    plot_box: VBox,
    plot: Callable[[str], None],
    description: _HTML,
    description_species: str | int,
    gene_display_name: Optional[Callable[[str], str]],
    on_gene_selected: Optional[Callable[[str], None]],
    show_gene_details: Optional[Callable[[], bool]],
    initial_gene: Optional[str],
    pathway_table: Optional[PathwayTable] = None,
    pathway_msg: Optional[_HTML] = None,
    reactome_species: str | int = "human",
) -> Callable[[], None]:
    """Wire clicks once and return a callback for revealing the selected gene.

    Each result table owns its lookups. Changing genes or removing the table
    invalidates callbacks even if the underlying HTTP request is still running.
    """
    pending: list[asyncio.Future] = []
    rendered_gene = ""

    def cancel_pending():
        for future in pending:
            future.cancel()
        pending.clear()

    def load(target: _HTML, label: str, fetch: Callable, display: Callable):
        target.value = (
            f'<span class="sc-annotation-loading" role="status">Loading {label}…</span>'
        )

        def finish(future=None):
            # A completed future may already be queued when the gene changes.
            if future is not None:
                if future.cancelled():
                    return
                if future not in pending:
                    future.exception()  # Consume a possible error from a stale lookup.
                    return
                pending.remove(future)
            try:
                display(fetch() if future is None else future.result())
            except Exception:
                logger.exception("Error loading %s", label)
                target.value = f"<em>Could not load {label}.</em>"

        try:
            loop = asyncio.get_running_loop()
        except RuntimeError:
            # Plain Python scripts have no kernel loop to dispatch updates.
            finish()
        else:
            # Only HTTP work runs in a worker. Widget writes stay on Jupyter's loop.
            future = loop.run_in_executor(None, fetch)
            pending.append(future)
            future.add_done_callback(finish)

    def render_selected():
        nonlocal rendered_gene
        gene = table.selected_gene
        if not gene or gene == rendered_gene:
            return
        if show_gene_details is not None and not show_gene_details():
            return

        rendered_gene = gene
        plot(gene)

        display_gene = (
            str(gene_display_name(gene)).strip() if gene_display_name else gene
        )

        def show_description(value):
            description.value = _format_gene_description(gene, value)

        load(
            description,
            "gene description",
            lambda: _fetch_gene_description_for_display(
                gene, species=description_species, display_gene=display_gene
            ),
            show_description,
        )

        if pathway_table is not None and pathway_msg is not None:
            def show_pathways(pathways):
                pathway_table.data = pathways
                safe_gene = escape(gene)
                pathway_msg.value = (
                    f"<b>Reactome pathways for {safe_gene}</b>"
                    if pathways
                    else f"<em>No Reactome pathways available for {safe_gene}.</em>"
                )

            load(
                pathway_msg,
                "Reactome pathways",
                lambda: fetch_pathways(gene, species=reactome_species),
                show_pathways,
            )

    def on_gene_click(change):
        nonlocal rendered_gene
        cancel_pending()
        rendered_gene = ""
        diagram.layout.display = "none"
        plot_box.layout.display = "none"
        description.value = ""
        if pathway_table is not None and pathway_msg is not None:
            pathway_table.selected_pathway = ""
            pathway_table.data = []
            pathway_msg.value = ""
        gene = change["new"]
        if gene and on_gene_selected is not None:
            try:
                on_gene_selected(gene)
            except Exception:
                logger.exception("Error handling gene selection for %s", gene)
        render_selected()

    def detach(change):
        if table not in change["new"]:
            cancel_pending()
            table.unobserve(on_gene_click, names="selected_gene")
            results.unobserve(detach, names="children")

    results.children = [table]
    results.observe(detach, names="children")
    table.observe(on_gene_click, names="selected_gene")
    if initial_gene:
        table.selected_gene = initial_gene
    return render_selected


# ─────────────────────────────────────────────────────────────────────────────
# Directional analysis results
# ─────────────────────────────────────────────────────────────────────────────

def show_directional_results(
    directional_results: list,
    *,
    selections_predicates: ipyw.VBox,
    pathway_table_container: ipyw.VBox,
    reactome_diagram_container: ipyw.VBox,
    df: pd.DataFrame,
    adata: AnnData,
    active_selection,           # Selection | None
    on_gene_selected: Optional[Callable[[str], None]],
    on_results_cleared: Callable,
    log: Callable,
    on_pathway_selected: Optional[Callable[[str], None]] = None,
    initial_gene: Optional[str] = None,
    show_gene_details: Optional[Callable[[], bool]] = None,
    gene_display_name: Optional[Callable[[str], str]] = None,
    gene_annotation_species: str | int = "human",
    reactome_species: str | int = "human",
) -> Callable[[], None]:
    """Populate the sidebar with gene correlation results and wire pathway interactions.

    Parameters
    ----------
    directional_results:
        List-of-lists returned by
        :meth:`ScSketch._compute_directional_analysis`.
    selections_predicates:
        The ``VBox`` that holds the gene table widget.
    pathway_table_container:
        The container ``VBox`` for the pathway table / projection plot.
    reactome_diagram_container:
        The container ``VBox`` for the Reactome SVG diagram.
    df:
        The working DataFrame (UMAP + metadata).
    adata:
        The AnnData object (for gene expression when not in ``df``).
    active_selection:
        Currently focused selection (may be ``None``).
    on_gene_selected:
        Optional callback invoked before rendering gene-specific secondary views.
    on_pathway_selected:
        Optional callback invoked before rendering a selected Reactome pathway.
    initial_gene:
        Optional gene to render immediately, used by session playback.
    show_gene_details:
        Optional callback returning whether the right-side gene detail panel
        should be populated. Multi-view mode uses this to keep an extra scatter
        view visible while still allowing gene clicks to recolor the embedding.
    gene_display_name:
        Optional callback for converting internal gene identifiers to readable
        table labels.
    gene_annotation_species:
        Species filter passed to MyGene.info gene annotation lookups.
    reactome_species:
        Species filter passed to Reactome pathway lookups.
    on_results_cleared:
        Callback invoked when the user clicks *Clear Results*.
    log:
        Debug logging callable (e.g. ``self._log``).

    Returns
    -------
    Callback to reveal the current gene without replaying the click.
    """
    all_results = []
    for i, result in enumerate(directional_results):
        for entry in result:
            if "reject" in entry and not entry["reject"]:
                continue
            gene = str(entry["attribute"])
            p_value = float(entry["interval"][1])
            all_results.append(
                {
                    "Gene": gene_display_name(gene) if gene_display_name else gene,
                    "_gene_id": gene,
                    "R": float(np.round(entry["interval"][0], 4)),
                    "_p_value": p_value,
                    "Selection": entry.get("direction", f"Selection {i + 1}"),
                }
            )

    results_df = pd.DataFrame(all_results)
    if not results_df.empty:
        results_df = results_df.dropna(subset=["R", "_p_value"])
        results_df["Discovery Score"] = discovery_scores(results_df["_p_value"])
        results_df = (
            results_df.sort_values(by="R", ascending=False)
            .drop(columns=["_p_value"])
            .reset_index(drop=True)
        )

    gene_table_widget = CorrelationTable(data=results_df.to_dict(orient="records"))
    pathway_table_widget = PathwayTable(data=[])

    pathway_table_container.layout.display = "none"
    reactome_diagram_container.layout.display = "none"

    gene_proj_plot = GeneProjectionPlot()
    gene_description = _HTML("")
    pathway_msg = _HTML("")

    plot_box = VBox(
        [gene_proj_plot],
        layout=Layout(
            flex="0 0 auto",
            height="300px",
            max_height="300px",
            min_height="300px",
            padding="0px",
            overflow="visible",
            align_self="stretch",
            display="none",
        ),
    )
    pathway_box = VBox(
        [gene_description, pathway_msg, pathway_table_widget],
        layout=Layout(flex="1 1 auto", overflow="auto"),
    )
    pathway_table_container.children = [plot_box, pathway_box]
    pathway_table_container.layout = Layout(
        display="flex",
        flex_direction="column",
        height="100%",
        max_height="100%",
        overflow="auto",
    )

    def plot(gene: str) -> None:
        try:
            if not active_selection or len(active_selection.points) == 0:
                log("No selections available for gene projection plot.")
                return

            sel = active_selection
            selected_indices = sel.points
            log(f"[plot] selection name={sel.name!r} n={len(selected_indices)}")

            pts = df.iloc[selected_indices][["x", "y"]].to_numpy(dtype=float)
            path = None if sel.path is None else np.asarray(sel.path, dtype=float)
            if path is not None and path.shape[0] >= 2:
                start_point = path[0]
                end_point = path[-1]
            else:
                start_point = pts[0]
                end_point = pts[-1]

            v = end_point - start_point
            nv = np.linalg.norm(v)
            if nv <= 1e-15:
                log("Degenerate selection; skipping plot.")
                return

            v = v / nv
            proj = np.dot(pts - start_point, v)
            span = float(proj.max() - proj.min()) or 1.0
            proj = (proj - proj.min()) / span

            if gene in df.columns:
                expr = pd.to_numeric(
                    df.iloc[selected_indices][gene],
                    errors="coerce",
                ).to_numpy(dtype=float)
                log(f"[plot] gene {gene!r} found in df columns (n={len(expr)})")
            else:
                sub = adata[selected_indices, [gene]].X
                if hasattr(sub, "toarray"):
                    sub = sub.toarray()
                expr = np.asarray(sub).ravel().astype(float)
                log(
                    f"[plot] gene {gene!r} NOT in df; "
                    f"loaded from adata (n={len(expr)})"
                )

            if not np.isfinite(expr).all():
                finite = np.isfinite(expr)
                if finite.any():
                    expr = np.where(finite, expr, float(np.median(expr[finite])))
                else:
                    log(f"Expression for {gene} has no finite values in the selection.")
                    return

            dx = proj.max() - proj.min()
            dy = expr.max() - expr.min()
            proj = (
                np.linspace(0, 1, len(proj))
                if dx <= 1e-12
                else (proj - proj.min()) / (dx + 1e-12)
            )
            expr = (
                np.zeros_like(expr)
                if dy <= 1e-12
                else (expr - expr.min()) / (dy + 1e-12)
            )

            plot_data = [
                {"projection": float(p), "expression": float(e)}
                for p, e in zip(proj, expr)
            ]
            gene_proj_plot.data = plot_data
            gene_proj_plot.gene = gene
            plot_box.layout.display = "block"
            log(
                f"[plot] {gene}: n={len(plot_data)} "
                f"proj=[{proj.min():.3f},{proj.max():.3f}]"
            )
        except Exception:
            logger.exception("Error rendering projection plot for %s", gene)

    interactive_svg_widget = InteractiveSVG()

    def on_pathway_click(change):
        pathway_id = change["new"]
        if (
            not pathway_id
            or gene_table_widget not in selections_predicates.children
            or not any(row["stId"] == pathway_id for row in pathway_table_widget.data)
        ):
            return
        if on_pathway_selected is not None:
            on_pathway_selected(pathway_id)
        svg_b64 = fetch_pathway_svg(pathway_id)
        if svg_b64 is None:
            return
        interactive_svg_widget.svg_content = svg_b64
        reactome_diagram_container.children = [interactive_svg_widget]
        reactome_diagram_container.layout.display = "block"
        log(f"[SVG] Loaded Reactome diagram for {pathway_id}")

    pathway_table_widget.observe(on_pathway_click, names=["selected_pathway"])
    log("Showing directional results...")
    return _wire_gene_details(
        table=gene_table_widget,
        results=selections_predicates,
        diagram=reactome_diagram_container,
        plot_box=plot_box,
        plot=plot,
        description=gene_description,
        description_species=gene_annotation_species,
        gene_display_name=gene_display_name,
        on_gene_selected=on_gene_selected,
        show_gene_details=show_gene_details,
        initial_gene=initial_gene,
        pathway_table=pathway_table_widget,
        pathway_msg=pathway_msg,
        reactome_species=reactome_species,
    )


# ─────────────────────────────────────────────────────────────────────────────
# Differential expression results
# ─────────────────────────────────────────────────────────────────────────────

def show_diffexpr_results(
    diff_results: list[dict],
    selection_label: str,
    *,
    selected_indices: Optional[np.ndarray],
    selections_predicates: ipyw.VBox,
    pathway_table_container: ipyw.VBox,
    reactome_diagram_container: ipyw.VBox,
    de_source_fn: Callable,      # () -> (X, var_names, source_tag)
    active_selection,            # Selection | None
    scatter,                     # Scatter | None
    on_gene_selected: Optional[Callable[[str], None]],
    log: Callable,
    initial_gene: Optional[str] = None,
    show_gene_details: Optional[Callable[[], bool]] = None,
    gene_display_name: Optional[Callable[[str], str]] = None,
    gene_annotation_species: str | int = "human",
) -> Optional[Callable[[], None]]:
    """Populate the sidebar with differential expression results and violin plots.

    Parameters
    ----------
    diff_results:
        List of dicts from :meth:`DiffExprEngine.compute`.
    selection_label:
        Human-readable name for the result set.
    selected_indices:
        Cell indices of the foreground group (may be ``None``).
    selections_predicates:
        VBox that will contain the gene table.
    pathway_table_container:
        Container for the violin/histogram plot.
    reactome_diagram_container:
        Container for the Reactome diagram (hidden for DE mode).
    de_source_fn:
        Callable returning ``(X, var_names, source_tag)`` — typically
        ``DiffExprEngine.de_source``.
    active_selection:
        Currently focused selection.
    scatter:
        The jscatter Scatter instance (for fallback selection lookup).
    on_gene_selected:
        Optional callback invoked before rendering gene-specific secondary views.
    initial_gene:
        Optional gene to render immediately, used by session playback.
    show_gene_details:
        Optional callback returning whether the right-side gene detail panel
        should be populated. Multi-view mode uses this to keep an extra scatter
        view visible while still allowing gene clicks to recolor the embedding.
    gene_display_name:
        Optional callback for converting internal gene identifiers to readable
        table labels.
    gene_annotation_species:
        Species filter passed to MyGene.info gene annotation lookups.
    log:
        Debug logging callable.

    Returns
    -------
    Callback to reveal the selected gene, or None for an empty result set.
    """
    if not diff_results:
        _clear_results(
            selections_predicates,
            pathway_table_container,
            reactome_diagram_container,
            message=(
                "<em>No differential results passed thresholds for "
                f"<b>{selection_label}</b>.</em>"
            ),
        )
        return

    rows = [
        {
            "Gene": gene_display_name(str(e["attribute"]))
            if gene_display_name
            else str(e["attribute"]),
            "_gene_id": str(e["attribute"]),
            "T": float(np.round(float(e["interval"][0]), 4)),
            "_p_value": float(e["interval"][1]),
            "Selection": selection_label,
        }
        for e in diff_results
    ]
    results_df = pd.DataFrame(rows).dropna(subset=["T", "_p_value"])
    results_df["Discovery Score"] = discovery_scores(results_df["_p_value"])
    results_df["_absT"] = results_df["T"].abs()
    results_df = (
        results_df.sort_values(by="_absT", ascending=False)
        .drop(columns=["_absT", "_p_value"])
        .reset_index(drop=True)
    )

    gene_table_widget = CorrelationTable(
        data=results_df.to_dict(orient="records"),
        columns=["Gene", "T", "Discovery Score", "Selection"],
    )

    violin = GeneViolinPlot()
    gene_description = _HTML("")
    title = _HTML("")
    plot_box = VBox(
        [title, violin],
        layout=Layout(
            flex="0 0 auto",
            # The cell counts can wrap above the 220px violin canvas.
            height="auto",
            min_height="270px",
            padding="0px",
            overflow="visible",
            align_self="stretch",
            display="none",
        ),
    )
    pathway_table_container.children = [gene_description, plot_box]
    pathway_table_container.layout.overflow = "auto"
    pathway_table_container.layout.display = "block"
    reactome_diagram_container.layout.display = "none"

    def plot(gene: str) -> None:
        try:
            X, var_names, _ = de_source_fn()
            if gene not in var_names:
                return
            gene_idx = int(var_names.index(gene))

            if selected_indices is not None:
                sel = np.unique(np.asarray(selected_indices, dtype=int))
            elif active_selection is not None:
                sel = np.unique(np.asarray(active_selection.points, dtype=int))
            elif scatter is not None:
                sel = np.unique(np.asarray(scatter.selection(), dtype=int))
            else:
                return

            n_obs = int(X.shape[0])
            if sel.size < 1 or sel.size >= n_obs:
                return

            max_samp = 5000
            rng = np.random.default_rng(0)
            sel_samp = rng.choice(sel, size=min(sel.size, max_samp), replace=False)
            mask = np.ones(n_obs, dtype=bool)
            mask[sel] = False
            bg_idx = np.flatnonzero(mask)
            bg_samp = rng.choice(bg_idx, size=min(bg_idx.size, max_samp), replace=False)

            def _extract(rows):
                col = X[rows, gene_idx]
                values = col.toarray() if hasattr(col, "toarray") else col
                return np.asarray(values).ravel().astype(float)

            sel_vals = _extract(sel_samp)
            bg_vals = _extract(bg_samp)

            sel_min = sel_vals.min() if sel_vals.size else 0.0
            bg_min = bg_vals.min() if bg_vals.size else 0.0
            sel_max = sel_vals.max() if sel_vals.size else 0.0
            bg_max = bg_vals.max() if bg_vals.size else 0.0
            vmin = float(min(sel_min, bg_min))
            vmax = float(max(sel_max, bg_max))
            if not (np.isfinite(vmin) and np.isfinite(vmax)):
                return
            if vmax <= vmin:
                vmax = vmin + 1e-6

            bins = np.linspace(vmin, vmax, 51)
            sel_hist, _ = np.histogram(sel_vals, bins=bins, density=True)
            bg_hist, _ = np.histogram(bg_vals, bins=bins, density=True)

            violin.gene = gene
            violin.data = {
                "bins": bins.tolist(),
                "selected": sel_hist.tolist(),
                "background": bg_hist.tolist(),
            }
            title.value = (
                f"<b>{escape(gene)}</b> — selected n={sel.size}, "
                f"background n={n_obs - sel.size} (sampled)"
            )
            plot_box.layout.display = "block"
        except Exception:
            logger.exception("Error rendering differential plot for %s", gene)

    return _wire_gene_details(
        table=gene_table_widget,
        results=selections_predicates,
        diagram=reactome_diagram_container,
        plot_box=plot_box,
        plot=plot,
        description=gene_description,
        description_species=gene_annotation_species,
        gene_display_name=gene_display_name,
        on_gene_selected=on_gene_selected,
        show_gene_details=show_gene_details,
        initial_gene=initial_gene,
    )


# ─────────────────────────────────────────────────────────────────────────────
# Clear helper
# ─────────────────────────────────────────────────────────────────────────────

def clear_results(
    selections_predicates: ipyw.VBox,
    pathway_table_container: ipyw.VBox,
    reactome_diagram_container: ipyw.VBox,
    message: Optional[str] = None,
) -> None:
    """Clear all result panels, optionally showing a status ``message``."""
    _clear_results(
        selections_predicates,
        pathway_table_container,
        reactome_diagram_container,
        message,
    )


def _clear_results(
    selections_predicates: ipyw.VBox,
    pathway_table_container: ipyw.VBox,
    reactome_diagram_container: ipyw.VBox,
    message: Optional[str] = None,
) -> None:
    if message:
        selections_predicates.children = (ipyw.HTML(message),)
    else:
        selections_predicates.children = ()
    pathway_table_container.children = ()
    pathway_table_container.layout.display = "none"
    reactome_diagram_container.children = ()
    reactome_diagram_container.layout.display = "none"
