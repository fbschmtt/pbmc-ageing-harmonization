import anndata as ad
import pandas as pd

from pbmc_pipeline.cell_type_colors import aifi_l2_colors, set_harmonized_celltype_palette


def test_optional_palette_is_loaded_when_present(tmp_path, monkeypatch):
    path = tmp_path / "colors.csv"
    path.write_text("AIFI_L2,AIFI_L2_color\nNaive CD4 T cell,#123456\n")
    monkeypatch.setenv("PBMC_AIFI_L2_COLORS", str(path))
    assert aifi_l2_colors() == {"Naive CD4 T cell": "#123456"}


def test_scanpy_palette_uses_aifi_colors_in_category_order(tmp_path, monkeypatch):
    path = tmp_path / "colors.csv"
    path.write_text(
        "AIFI_L2,AIFI_L2_color\nNaive CD4 T cell,#123456\nMemory CD4 T cell,#abcdef\n"
    )
    monkeypatch.setenv("PBMC_AIFI_L2_COLORS", str(path))
    adata = ad.AnnData(
        obs=pd.DataFrame(
            {"harmonized_celltype": pd.Categorical(["Naive CD4 T cell", "Memory CD4 T cell"])},
            index=["cell_1", "cell_2"],
        )
    )

    set_harmonized_celltype_palette(adata)

    assert adata.uns["harmonized_celltype_colors"] == [
        "#abcdef",
        "#123456",
    ]


def test_missing_palette_uses_stable_colors_across_category_subsets(tmp_path, monkeypatch):
    monkeypatch.setenv("PBMC_AIFI_L2_COLORS", str(tmp_path / "missing.csv"))
    assert aifi_l2_colors() == {}
    both = ad.AnnData(obs=pd.DataFrame(
        {"harmonized_celltype": ["Naive CD4 T cell", "Treg"]}, index=["cell_1", "cell_2"]
    ))
    one = ad.AnnData(obs=pd.DataFrame({"harmonized_celltype": ["Treg"]}, index=["cell_1"]))
    set_harmonized_celltype_palette(both)
    set_harmonized_celltype_palette(one)
    assert one.uns["harmonized_celltype_colors"][0] == both.uns["harmonized_celltype_colors"][1]
    assert both.uns["harmonized_celltype_colors"][0] != both.uns["harmonized_celltype_colors"][1]
