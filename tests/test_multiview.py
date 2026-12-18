import asyncio

import ipywidgets as ipyw
import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from jscatter import Line, Scatter
from scsketch._action_log import apply_action_log_entry
from scsketch._ui import _COLUMNS_MULTIVIEW, _COLUMNS_THREE, _COLUMNS_TWO
from scsketch._utils import Selection
from scsketch.scsketch import ScSketch


def _adata():
    adata = AnnData(
        X=np.array(
            [
                [0.0, 4.0],
                [1.0, 3.0],
                [2.0, 2.0],
                [3.0, 1.0],
            ]
        ),
        obs={"cluster": ["A", "B", "A", "C"]},
    )
    adata.obs_names = [f"cell_{i}" for i in range(4)]
    adata.var_names = ["GeneA", "GeneB"]
    adata.obsm["X_umap"] = np.array(
        [
            [0.0, 0.0],
            [1.0, 0.0],
            [0.0, 1.0],
            [1.0, 1.0],
        ]
    )
    return adata


def _extra_view(adata):
    data = pd.DataFrame(
        {
            "PC1": [0.0, 1.0, 2.0, 3.0],
            "PC2": [3.0, 2.0, 1.0, 0.0],
            "cluster": adata.obs["cluster"].astype(str).to_numpy(),
        },
        index=adata.obs_names,
    )
    return Scatter(data=data, x="PC1", y="PC2", color_by="cluster")


def _selection(points):
    return Selection(
        index=1,
        name="Selection 1",
        points=np.array(points),
        color="#00dadb",
        lasso=Line([[0, 0], [1, 0], [1, 1], [0, 0]]),
        hull=Line([[0, 0], [1, 0], [1, 1], [0, 0]]),
    )


def test_extra_views_enable_multi_view_panel_and_share_color_map():
    adata = _adata()
    pca = _extra_view(adata)

    sketch = ScSketch(
        adata=adata,
        metadata_cols=["cluster"],
        color_by_default="cluster",
        extra_views={"PCA": pca},
    )

    assert sketch._ctrl.multi_view_toggle.value is True
    assert sketch._ctrl.multi_view_container.layout.display == "flex"
    assert sketch._ctrl.pathway_table_container.layout.display == "none"
    assert pca.width() == "auto"
    assert pca.height() == sketch._extra_view_size
    assert pca._color_map_order == list(sketch.categorical_color_maps["cluster"])


def test_sidebar_cap_follows_multiview_and_survives_details_layout_replacement():
    adata = _adata()
    sketch = ScSketch(
        adata=adata,
        metadata_cols=["cluster"],
        color_by_default="cluster",
        extra_views={"PCA": _extra_view(adata)},
    )
    ctrl = sketch._ctrl
    workspace = next(w for w in ctrl.ui.children if "sc-workspace" in w._dom_classes)
    assert workspace.layout.grid_template_columns == _COLUMNS_MULTIVIEW
    assert "360px" in _COLUMNS_MULTIVIEW

    ctrl.multi_view_toggle.value = False
    assert workspace.layout.grid_template_columns == _COLUMNS_TWO
    ctrl.pathway_table_container.children = (ipyw.HTML("Gene details"),)
    ctrl.pathway_table_container.layout = ipyw.Layout(display="flex")
    assert workspace.layout.grid_template_columns == _COLUMNS_THREE
    ctrl.multi_view_toggle.value = True
    assert workspace.layout.grid_template_columns == _COLUMNS_MULTIVIEW
    ctrl.multi_view_toggle.value = False
    assert workspace.layout.grid_template_columns == _COLUMNS_THREE
    ctrl.pathway_table_container.layout.display = "none"
    assert workspace.layout.grid_template_columns == _COLUMNS_TWO


def test_only_pca_views_opt_in_to_camera_fit():
    adata = _adata()
    sketch = ScSketch(
        adata=adata,
        metadata_cols=["cluster"],
        color_by_default="cluster",
        extra_views={"PCA plot": _extra_view(adata), "tSNE": _extra_view(adata)},
    )
    ctrl = sketch._ctrl
    _, pca, _, tsne = ctrl.multi_view_container.children
    assert "sc-pca-view" in pca._dom_classes
    assert "sc-pca-view" not in tsne._dom_classes
    assert "sc-pca-view" not in ctrl.plot_wrapper._dom_classes


def test_extra_view_selection_syncs_with_main_scatter():
    adata = _adata()
    pca = _extra_view(adata)
    sketch = ScSketch(
        adata=adata,
        metadata_cols=["cluster"],
        color_by_default="cluster",
        extra_views={"PCA": pca},
    )

    sketch._main_selection_multi_view_handler({"new": [0, 2]})
    assert np.asarray(pca.selection()).tolist() == [0, 2]

    sketch._extra_view_selection_handler({"new": [1, 3]})
    assert np.asarray(sketch.scatter.selection()).tolist() == [1, 3]


def test_gene_expression_coloring_syncs_to_extra_views():
    adata = _adata()
    pca = _extra_view(adata)
    sketch = ScSketch(
        adata=adata,
        metadata_cols=["cluster"],
        color_by_default="cluster",
        extra_views={"PCA": pca},
    )

    sketch._color_embedding_by_gene("GeneA")

    assert pca._color_by == "Custom Color Data"
    assert pca._color_labeling["variable"] == "GeneA"
    np.testing.assert_allclose(pca._color_data.to_numpy(), [0.0, 1.0, 2.0, 3.0])


def test_active_saved_selection_stays_highlighted_when_main_selection_clears():
    adata = _adata()
    pca = _extra_view(adata)
    sketch = ScSketch(
        adata=adata,
        metadata_cols=["cluster"],
        color_by_default="cluster",
        extra_views={"PCA": pca},
    )
    sketch.active_selection = _selection([0, 2])

    sketch._main_selection_multi_view_handler({"new": []})

    assert np.asarray(pca.selection()).tolist() == [0, 2]


def test_gene_expression_coloring_reapplies_extra_view_selection_highlight(monkeypatch):
    adata = _adata()
    pca = _extra_view(adata)
    sketch = ScSketch(
        adata=adata,
        metadata_cols=["cluster"],
        color_by_default="cluster",
        extra_views={"PCA": pca},
    )
    sketch.active_selection = _selection([0, 2])
    sketch._sync_extra_views_to_active_selection()
    calls = []
    original_selection = pca.selection

    def selection_spy(*args, **kwargs):
        if args:
            calls.append(np.asarray(args[0], dtype=int).tolist())
        return original_selection(*args, **kwargs)

    monkeypatch.setattr(pca, "selection", selection_spy)

    sketch._color_embedding_by_gene("GeneA")

    assert np.asarray(pca.selection()).tolist() == [0, 2]
    assert calls[-2:] == [[], [0, 2]]
    assert pca._color_by == "Custom Color Data"
    assert pca._color_labeling["variable"] == "GeneA"


def test_multi_view_toggle_action_restores_panel_state():
    adata = _adata()
    pca = _extra_view(adata)
    sketch = ScSketch(
        adata=adata,
        metadata_cols=["cluster"],
        color_by_default="cluster",
        extra_views={"PCA": pca},
    )

    message = apply_action_log_entry(
        sketch,
        {"type": "toggle_multi_view", "payload": {"multi_view": False}},
    )

    assert message == "Restored multi-view to False."
    assert sketch._ctrl.multi_view_toggle.value is False
    assert sketch._ctrl.multi_view_container.layout.display == "none"


def test_session_round_trip_restores_multi_view_toggle_state():
    adata = _adata()
    sketch = ScSketch(
        adata=adata,
        metadata_cols=["cluster"],
        color_by_default="cluster",
        extra_views={"PCA": _extra_view(adata)},
    )
    sketch._ctrl.multi_view_toggle.value = False

    session = sketch.export_session()
    target = ScSketch(
        adata=adata,
        metadata_cols=["cluster"],
        color_by_default="cluster",
        extra_views={"PCA": _extra_view(adata)},
    )
    target.load_session(session)

    assert session["state"]["multi_view"] is False
    assert target._ctrl.multi_view_toggle.value is False
    assert target._ctrl.multi_view_container.layout.display == "none"


def _show_gene_results(mode, *, initial_gene=None):
    adata = _adata()
    sketch = ScSketch(
        adata=adata,
        metadata_cols=["cluster"],
        color_by_default="cluster",
        extra_views={"PCA": _extra_view(adata)},
    )
    rows = [
        {"attribute": gene, "interval": (0.8, 0.001)}
        for gene in adata.var_names
    ]
    if mode == "directional":
        sketch.scatter.widget.lasso_type = "brush"
        sketch.active_selection = _selection([0, 1])
        sketch._show_directional_results([rows], initial_gene=initial_gene)
    else:
        sketch.scatter.widget.lasso_type = "freeform"
        sketch._show_diffexpr_results(
            rows, "Unsaved selection", selected_indices=np.array([0, 1]),
            initial_gene=initial_gene,
        )
    return sketch


@pytest.mark.parametrize("mode", ["directional", "differential"])
def test_toggle_reveals_latest_gene_without_replaying_click(monkeypatch, mode):
    calls = []

    def description(gene, *, species):
        calls.append(gene)
        return {"symbol": gene}

    monkeypatch.setattr("scsketch._results.fetch_gene_description", description)
    monkeypatch.setattr("scsketch._results.fetch_pathways", lambda *a, **kw: [])
    sketch = _show_gene_results(mode, initial_gene="GeneA")
    ctrl = sketch._ctrl
    table = ctrl.selections_predicates.children[0]
    plot_box = ctrl.pathway_table_container.children[0 if mode == "directional" else 1]
    plot = plot_box.children[-1]
    assert table.selected_gene == "GeneA"
    assert calls == []
    assert ctrl.multi_view_toggle.value
    assert plot_box.layout.display == "none"

    for gene in ("GeneA", "GeneB"):
        ctrl.multi_view_toggle.value = True
        table.selected_gene = gene
        assert plot_box.layout.display == "none"
        assert gene not in calls
        actions = len(sketch.action_log)
        ctrl.multi_view_toggle.value = False
        assert ctrl.multi_view_container.layout.display == "none"
        assert ctrl.pathway_table_container.layout.display != "none"
        assert plot_box.layout.display == "block"
        assert plot.gene == gene
        assert calls[-1] == gene
        assert [a["type"] for a in sketch.action_log[actions:]] == ["toggle_multi_view"]
        if mode == "directional":
            assert len(plot.data) == 2
            expected = 0 if gene == "GeneA" else 1
            assert plot.data[0]["expression"] == pytest.approx(expected)
        else:
            assert len(plot.data["selected"]) == len(plot.data["background"]) == 50
            assert "selected n=2" in plot_box.children[0].value

    ctrl.multi_view_toggle.value = True
    ctrl.multi_view_toggle.value = False
    assert calls == ["GeneA", "GeneB"]
    sketch._clear_results_display()
    ctrl.multi_view_toggle.value = True
    ctrl.multi_view_toggle.value = False
    assert not ctrl.pathway_table_container.children
    assert ctrl.pathway_table_container.layout.display == "none"


def test_plots_precede_lookups_and_stale_completions_are_ignored(monkeypatch):
    async def exercise():
        loop = asyncio.get_running_loop()
        requests = []

        def submit(executor, fn):
            future = loop.create_future()
            requests.append(future)
            return future

        monkeypatch.setattr(loop, "run_in_executor", submit)
        sketch = _show_gene_results("directional")
        ctrl = sketch._ctrl
        table = ctrl.selections_predicates.children[0]
        plot_box, info = ctrl.pathway_table_container.children
        description, message, pathways = info.children
        table.selected_gene = "GeneA"
        assert requests == []
        ctrl.multi_view_toggle.value = False
        assert plot_box.children[0].gene == "GeneA"
        assert "Loading gene description" in description.value
        assert "Loading Reactome pathways" in message.value
        old_description, old_pathways = requests
        old_pathways.set_result([{"name": "Old pathway", "stId": "R-OLD"}])
        await asyncio.sleep(0)
        assert pathways.data and "Loading" not in message.value
        assert "Loading" in description.value

        # The old reply has already arrived but its UI update is still queued.
        old_description.set_result({"symbol": "GeneA"})
        table.selected_gene = "GeneB"
        await asyncio.sleep(0)
        assert plot_box.children[0].gene == "GeneB"
        assert not pathways.data
        assert "Loading" in description.value and "GeneA" not in description.value
        requests[2].set_result({"symbol": "GeneB"})
        requests[3].set_exception(TimeoutError())
        await asyncio.sleep(0)
        assert "GeneB" in description.value
        assert "Could not load" in message.value
        assert plot_box.layout.display == "block"

        table.selected_gene = "GeneA"
        sketch.scatter.widget.lasso_type = "freeform"
        assert all(f.cancelled() for f in requests[-2:])
        sketch._show_diffexpr_results(
            [{"attribute": "GeneB", "interval": (4, 0.001)}],
            "Current selection", selected_indices=np.array([0, 1]),
        )
        ctrl.selections_predicates.children[0].selected_gene = "GeneB"
        description, plot_box = ctrl.pathway_table_container.children
        assert plot_box.children[1].gene == "GeneB"
        assert "Loading gene description" in description.value
        assert len(requests) == 7  # DE only needs the description.
        sketch._clear_results_display()
        assert requests[-1].cancelled()
        assert not ctrl.pathway_table_container.children

    asyncio.run(exercise())
