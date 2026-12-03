"""The optional external overview of the Sentinel-2 all-bands and index VRTs.

Scenes are the ones of ``test_s2_band_presets.py`` and ``test_s2_indices.py``:
small band files without resolution levels, so a reduced read is GDAL's nearest
one of the full file, which numpy can repeat. Every overview byte GDAL reads
back is compared with that read, encoded as the VRT encodes it and averaged.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("rasterio")
gdal = pytest.importorskip("osgeo.gdal")

from pysent import s2 as s2_module  # noqa: E402
from pysent import vrt as vrt_module  # noqa: E402
from pysent.vrt import (  # noqa: E402
    S2_INDICES,
    build_sentinel_s2_all_bands_vrt,
    build_sentinel_s2_index_vrt,
    build_sentinel_s2_vrt,
)
from test_s2_band_presets import L2A_BANDS, _scene  # noqa: E402
from test_s2_indices import _encode, _make_scene, _reference  # noqa: E402

gdal.UseExceptions()


@pytest.fixture
def scene(tmp_path, s2_rgb, monkeypatch):
    sources = _scene(tmp_path, s2_rgb, L2A_BANDS, scl=True)
    monkeypatch.setattr(s2_module, "_collect_sentinel_s2_band_sources", lambda _input: dict(sources))
    monkeypatch.setattr(vrt_module, "_s2_band_file", lambda subdataset, _band: subdataset)
    return {"input": "scene.zip", "sources": sources}


@pytest.fixture
def index_scene(tmp_path, s2_rgb, monkeypatch):
    return _make_scene(tmp_path, s2_rgb, monkeypatch)


def _nearest(path: str, size: tuple[int, int]) -> np.ndarray:
    dataset = gdal.Open(path)
    return dataset.GetRasterBand(1).ReadAsArray(buf_xsize=size[0], buf_ysize=size[1])


def _average(data: np.ndarray) -> np.ndarray:
    """2x2 means without the zeros, a pixel at a time: the plain statement of what a level is."""
    out = np.zeros(((data.shape[0] + 1) // 2, (data.shape[1] + 1) // 2), np.uint8)
    for row in range(out.shape[0]):
        for column in range(out.shape[1]):
            block = data[2 * row:2 * row + 2, 2 * column:2 * column + 2]
            valid = block[block > 0]
            if valid.size:
                out[row, column] = math.floor(valid.mean() + 0.5)
    return out


def _levels(path: str, band: int) -> tuple[np.ndarray, np.ndarray]:
    dataset = gdal.Open(path)
    raster = dataset.GetRasterBand(band)
    assert raster.GetOverviewCount() == 2
    return raster.GetOverview(0).ReadAsArray(), raster.GetOverview(1).ReadAsArray()


@pytest.mark.parametrize("cloud_mask", [False, True])
def test_the_all_bands_overview_is_the_stretched_average(tmp_path, scene, cloud_mask):
    result = build_sentinel_s2_all_bands_vrt(
        input_dataset=scene["input"], output_path=tmp_path / "all.vrt",
        processing_options={"overviews": True, "cloud_mask": cloud_mask},
    )
    overview = tmp_path / "all.vrt.ovr"
    assert result["sidecar_paths"] == [str(overview)] and overview.exists()
    assert result["overview_factors"] == [8, 16]
    assert gdal.Open(result["path"]).GetMetadataItem("PYSENT_OVERVIEW_FACTORS") == "8,16"
    width, height = result["width"], result["height"]
    size = (math.ceil(width / 4), math.ceil(height / 4))
    masked = np.zeros(size[::-1], bool)
    if cloud_mask:
        masked = np.isin(_nearest(scene["sources"]["SCL"]["subdataset_name"], size), result["cloud_mask"]["classes"])
        assert masked.any()
    for position, name in enumerate(result["bands"], start=1):
        lut = s2_module._stretch_lut(
            result["stretch"]["p_low"][position - 1], result["stretch"]["p_high"][position - 1],
            result["stretch"]["gamma"], 65536, 0,
        )
        fine = lut[_nearest(result["sources"][position - 1], size)]
        fine[masked] = 0
        first, second = _levels(result["path"], position)
        assert first.shape == (math.ceil(height / 8), math.ceil(width / 8))
        assert second.shape == (math.ceil(height / 16), math.ceil(width / 16))
        np.testing.assert_array_equal(first, _average(fine), err_msg=name)
        np.testing.assert_array_equal(second, _average(first), err_msg=name)


def test_a_coarse_read_comes_from_the_overview(tmp_path, scene):
    result = build_sentinel_s2_all_bands_vrt(
        input_dataset=scene["input"], output_path=tmp_path / "all.vrt", processing_options={"overviews": True},
    )
    first, _ = _levels(result["path"], 4)
    dataset = gdal.Open(result["path"])
    read = dataset.GetRasterBand(4).ReadAsArray(buf_xsize=first.shape[1], buf_ysize=first.shape[0])
    np.testing.assert_array_equal(read, first)


@pytest.mark.parametrize("name", sorted(S2_INDICES))
def test_the_index_overview_is_the_index_averaged(tmp_path, index_scene, name):
    result = build_sentinel_s2_index_vrt(
        input_dataset=index_scene["input"], index=name, output_path=tmp_path / f"{name}.vrt",
        processing_options={"overviews": True},
    )
    factor = 4 if result["resolution"] == 20.0 else 8
    assert result["overview_factors"] == [factor, 2 * factor]
    assert result["sidecar_paths"] == [str(tmp_path / f"{name}.vrt.ovr")]
    size = (math.ceil(2 * result["width"] / factor), math.ceil(2 * result["height"] / factor))
    a, b = (_nearest(path, size).astype(np.float64) for path in result["sources"])
    fine = _encode(_reference(a, b, -1000.0).astype(np.float32).astype(np.float64))  # the band is Float32
    first, second = _levels(result["path"], 1)
    np.testing.assert_array_equal(first, _average(fine))
    np.testing.assert_array_equal(second, _average(first))
    overview = gdal.Open(str(tmp_path / f"{name}.vrt.ovr"))
    own = gdal.Open(result["path"])
    table, expected = overview.GetRasterBand(1).GetColorTable(), own.GetRasterBand(1).GetColorTable()
    assert [table.GetColorEntry(i) for i in range(256)] == [expected.GetColorEntry(i) for i in range(256)]


def test_overviews_are_off_by_default_and_leave_the_vrt_as_it_was(tmp_path, scene):
    outputs = {}
    for label, options in (("absent", None), ("off", {"overviews": False}), ("on", {"overviews": True})):
        folder = tmp_path / label
        result = build_sentinel_s2_all_bands_vrt(
            input_dataset=scene["input"], output_path=folder / "all.vrt", processing_options=options,
        )
        outputs[label] = Path(result["path"]).read_bytes()
        assert sorted(p.name for p in folder.iterdir()) == (
            ["all.vrt", "all.vrt.ovr"] if label == "on" else ["all.vrt"]
        )
        if label != "on":
            assert result["sidecar_paths"] == [] and result["overview_factors"] is None
    assert outputs["absent"] == outputs["off"]
    assert b"OVERVIEW" not in outputs["off"]
    # With it, the only difference in the VRT is the line that records it.
    extra = [line for line in outputs["on"].splitlines() if line not in outputs["off"].splitlines()]
    assert len(extra) == 1 and b"PYSENT_OVERVIEW_FACTORS" in extra[0]


@pytest.mark.parametrize("builder", ["index", "all"])
def test_a_rebuild_without_overviews_removes_the_old_one(tmp_path, index_scene, builder):
    def build(options):
        if builder == "index":
            return build_sentinel_s2_index_vrt(
                input_dataset=index_scene["input"], index="ndvi", output_path=tmp_path / "x.vrt",
                processing_options=options,
            )
        return build_sentinel_s2_all_bands_vrt(
            input_dataset=index_scene["input"], output_path=tmp_path / "x.vrt", processing_options=options,
        )

    build({"overviews": True})
    assert (tmp_path / "x.vrt.ovr").exists()
    build(None)
    assert not (tmp_path / "x.vrt.ovr").exists()


def test_a_failed_vrt_leaves_no_overview(tmp_path, scene, monkeypatch):
    def fail(*_args, **_kwargs):
        raise RuntimeError("disk full")

    monkeypatch.setattr(vrt_module, "_write_vrt", fail)
    with pytest.raises(RuntimeError, match="disk full"):
        build_sentinel_s2_all_bands_vrt(
            input_dataset=scene["input"], output_path=tmp_path / "out" / "all.vrt",
            processing_options={"overviews": True},
        )
    assert list((tmp_path / "out").iterdir()) == []


def test_where_overviews_are_refused(tmp_path, index_scene):
    out = tmp_path / "x.vrt"
    with pytest.raises(ValueError, match="values"):
        build_sentinel_s2_index_vrt(
            input_dataset=index_scene["input"], index="ndvi", output_path=out,
            processing_options={"overviews": True, "values": True},
        )
    with pytest.raises(ValueError, match="netCDF"):
        build_sentinel_s2_all_bands_vrt(
            input_dataset="scene.nc", output_path=out, processing_options={"overviews": True},
        )
    with pytest.raises(ValueError, match="all-bands and index"):
        build_sentinel_s2_vrt(
            input_dataset=index_scene["input"], product="true_color", output_path=out,
            processing_options={"overviews": True},
        )
    with pytest.raises(ValueError, match="True or False"):
        build_sentinel_s2_all_bands_vrt(
            input_dataset=index_scene["input"], output_path=out, processing_options={"overviews": "false"},
        )
    assert not out.exists()
