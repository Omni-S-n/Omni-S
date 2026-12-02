"""Unit and CLI integration tests for Omni-S data generation, conversion, and validation."""

from __future__ import annotations

import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io as scipy_io
from scipy import sparse


REPO_ROOT = Path(__file__).resolve().parent.parent
GEN_SCRIPT = REPO_ROOT / "tests" / "fixtures" / "generate_synthetic_st.py"
VALIDATE_SCRIPT = REPO_ROOT / "components" / "dataprocess" / "validate_and_align.py"
CONVERTER_SCRIPT = REPO_ROOT / "components" / "data" / "converters" / "dlpfc_to_omni_s.py"
FIXTURE_DIR = REPO_ROOT / "tests" / "fixtures" / "synthetic_st"


def _run_cli(script: Path, *args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(script), *args],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        encoding="utf-8",
    )


def _make_valid_adata(n_obs: int = 20, n_vars: int = 15, sparse_x: bool = False) -> ad.AnnData:
    rng = np.random.default_rng(123)
    x_data = rng.integers(0, 20, size=(n_obs, n_vars)).astype(np.float32)
    x_mat: np.ndarray | sparse.csr_matrix = sparse.csr_matrix(x_data) if sparse_x else x_data

    obs_names = [f"spot_{i}" for i in range(n_obs)]
    var_names = [f"Gene_{j}" for j in range(n_vars)]
    obs = pd.DataFrame(
        {
            "sample_id": ["sample_test"] * n_obs,
            "slice_id": np.array([1 if i < n_obs // 2 else 2 for i in range(n_obs)], dtype=np.int64),
        },
        index=obs_names,
    )
    adata = ad.AnnData(X=x_mat, obs=obs, var=pd.DataFrame(index=var_names))
    adata.obsm["spatial"] = rng.uniform(0.0, 100.0, size=(n_obs, 2)).astype(np.float32)
    adata.uns["omni_s"] = {
        "schema_version": "0.2",
        "granularity": "spot",
        "coord_unit": "pixel",
        "pixel_to_um": 1.0,
        "is_true_3d": False,
    }
    return adata


class TestSyntheticFixture(unittest.TestCase):
    def test_committed_fixture_exists_and_conforms_to_schema(self) -> None:
        h5ad_path = FIXTURE_DIR / "synthetic_st.h5ad"
        csv_path = FIXTURE_DIR / "sc_reference.csv"
        self.assertTrue(h5ad_path.is_file())
        self.assertTrue(csv_path.is_file())

        total_bytes = h5ad_path.stat().st_size + csv_path.stat().st_size
        self.assertLess(total_bytes, 300 * 1024)

        adata = ad.read_h5ad(h5ad_path)
        self.assertEqual(adata.shape, (384, 60))
        self.assertEqual(adata.obs_names[0], "spot_s1_0")
        self.assertEqual(adata.obs_names[191], "spot_s1_191")
        self.assertEqual(adata.obs_names[192], "spot_s2_0")
        self.assertEqual(adata.obs_names[-1], "spot_s2_191")

        self.assertTrue((adata.obs["sample_id"] == "demo1_synthetic").all())
        self.assertEqual(set(adata.obs["slice_id"].unique()), {1, 2})
        self.assertEqual((adata.obs["slice_id"] == 1).sum(), 192)
        self.assertEqual((adata.obs["slice_id"] == 2).sum(), 192)
        self.assertEqual(
            set(adata.obs["ground_truth_domain"].unique()),
            {"Domain_0", "Domain_1", "Domain_2", "Domain_3"},
        )

        self.assertEqual(adata.obsm["spatial"].shape, (384, 2))
        self.assertEqual(adata.obsm["spatial"].dtype, np.float32)
        self.assertEqual(adata.obsm["ground_truth_proportions"].shape, (384, 4))
        self.assertEqual(adata.obsm["ground_truth_proportions"].dtype, np.float32)
        np.testing.assert_allclose(
            adata.obsm["ground_truth_proportions"].sum(axis=1),
            np.ones(384, dtype=np.float32),
            atol=1e-5,
        )

        self.assertEqual(adata.X.dtype, np.float32)
        x_arr = np.asarray(adata.X)
        self.assertTrue(np.all(np.isfinite(x_arr)))
        self.assertTrue(np.all(x_arr >= 0))
        self.assertTrue(np.all(x_arr == np.floor(x_arr)))

        self.assertEqual(
            dict(adata.uns["omni_s"]),
            {
                "schema_version": "0.2",
                "granularity": "spot",
                "coord_unit": "pixel",
                "pixel_to_um": 1.0,
                "is_true_3d": False,
            },
        )

        ref_df = pd.read_csv(csv_path, index_col=0, encoding="utf-8")
        self.assertEqual(ref_df.index.name, "cell_type")
        self.assertEqual(list(ref_df.index), [f"CellType_{i}" for i in range(4)])
        self.assertEqual(list(ref_df.columns), [f"Gene_{i}" for i in range(60)])
        self.assertTrue(np.all(ref_df.to_numpy() >= 0))


class TestValidateAndAlign(unittest.TestCase):
    def test_valid_alignment_preserves_raw_counts(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            out_h5ad = tmp / "out" / "validated.h5ad"
            res = _run_cli(
                VALIDATE_SCRIPT,
                "--input",
                str(FIXTURE_DIR / "synthetic_st.h5ad"),
                "--output",
                str(out_h5ad),
                "--sc-ref",
                str(FIXTURE_DIR / "sc_reference.csv"),
            )
            self.assertEqual(res.returncode, 0, msg=res.stderr)
            self.assertTrue(out_h5ad.is_file())
            aligned_ref_path = out_h5ad.parent / "aligned_sc_reference.csv"
            self.assertTrue(aligned_ref_path.is_file())

            orig = ad.read_h5ad(FIXTURE_DIR / "synthetic_st.h5ad")
            out = ad.read_h5ad(out_h5ad)
            np.testing.assert_array_equal(np.asarray(orig.X), np.asarray(out.X))

    def test_sparse_and_reordered_gene_intersection(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            in_h5ad = tmp / "sparse.h5ad"
            ref_csv = tmp / "ref.csv"
            out_h5ad = tmp / "aligned.h5ad"
            out_ref = tmp / "aligned_ref.csv"

            adata = _make_valid_adata(n_obs=16, n_vars=15, sparse_x=True)
            adata.write_h5ad(in_h5ad)

            # Only 12 genes overlap and in reversed order + extra genes
            ref_cols = [f"Gene_{j}" for j in range(11, -1, -1)] + ["Extra_1", "Extra_2"]
            ref_df = pd.DataFrame(
                np.ones((3, len(ref_cols)), dtype=np.float32),
                index=pd.Index(["CT_A", "CT_B", "CT_C"], name="cell_type"),
                columns=ref_cols,
            )
            ref_df.to_csv(ref_csv, encoding="utf-8")

            res = _run_cli(
                VALIDATE_SCRIPT,
                "--input",
                str(in_h5ad),
                "--output",
                str(out_h5ad),
                "--sc-ref",
                str(ref_csv),
                "--sc-ref-out",
                str(out_ref),
            )
            self.assertEqual(res.returncode, 0, msg=res.stderr)

            aligned_adata = ad.read_h5ad(out_h5ad)
            aligned_ref = pd.read_csv(out_ref, index_col=0, encoding="utf-8")
            expected_genes = [f"Gene_{j}" for j in range(12)]
            self.assertEqual(list(aligned_adata.var_names), expected_genes)
            self.assertEqual(list(aligned_ref.columns), expected_genes)

            np.testing.assert_array_equal(
                adata[:, expected_genes].X.toarray(),
                aligned_adata.X.toarray(),
            )

    def test_rejects_invalid_inputs(self) -> None:
        cases: list[tuple[str, callable]] = [
            ("negative_dense_x", lambda a: setattr(a, "X", np.where(np.arange(a.X.size).reshape(a.X.shape) == 0, -1.0, a.X))),
            ("nan_dense_x", lambda a: setattr(a, "X", np.where(np.arange(a.X.size).reshape(a.X.shape) == 0, np.nan, a.X))),
            ("missing_spatial", lambda a: a.obsm.pop("spatial")),
            ("bad_spatial_shape", lambda a: a.obsm.__setitem__("spatial", np.zeros((a.n_obs, 3), dtype=np.float32))),
            ("nan_spatial", lambda a: a.obsm.__setitem__("spatial", np.full((a.n_obs, 2), np.nan, dtype=np.float32))),
            ("float_slice_id", lambda a: a.obs.__setitem__("slice_id", np.ones(a.n_obs, dtype=np.float64))),
            ("zero_slice_id", lambda a: a.obs.__setitem__("slice_id", np.zeros(a.n_obs, dtype=np.int64))),
            ("missing_sample_id", lambda a: a.obs.drop(columns=["sample_id"], inplace=True)),
            ("missing_omni_s_key", lambda a: a.uns["omni_s"].pop("is_true_3d")),
        ]

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            for name, mutator in cases:
                with self.subTest(case=name):
                    adata = _make_valid_adata()
                    mutator(adata)
                    in_path = tmp / f"{name}.h5ad"
                    out_path = tmp / f"{name}_out.h5ad"
                    adata.write_h5ad(in_path)

                    res = _run_cli(VALIDATE_SCRIPT, "--input", str(in_path), "--output", str(out_path))
                    self.assertNotEqual(res.returncode, 0)
                    self.assertIn("ERROR:", res.stderr)

    def test_rejects_sparse_negative_and_small_gene_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            adata = _make_valid_adata(sparse_x=True)
            adata.X.data[0] = -2.0
            bad_sparse = tmp / "bad_sparse.h5ad"
            adata.write_h5ad(bad_sparse)

            res_sparse = _run_cli(
                VALIDATE_SCRIPT,
                "--input",
                str(bad_sparse),
                "--output",
                str(tmp / "bad_sparse_out.h5ad"),
            )
            self.assertNotEqual(res_sparse.returncode, 0)
            self.assertIn("ERROR:", res_sparse.stderr)

            good_adata = _make_valid_adata()
            good_path = tmp / "good.h5ad"
            good_adata.write_h5ad(good_path)

            small_ref = pd.DataFrame(
                np.ones((2, 5), dtype=np.float32),
                index=pd.Index(["C0", "C1"], name="cell_type"),
                columns=[f"Gene_{j}" for j in range(5)],
            )
            small_ref_path = tmp / "small_ref.csv"
            small_ref.to_csv(small_ref_path, encoding="utf-8")

            res_overlap = _run_cli(
                VALIDATE_SCRIPT,
                "--input",
                str(good_path),
                "--output",
                str(tmp / "overlap_out.h5ad"),
                "--sc-ref",
                str(small_ref_path),
            )
            self.assertNotEqual(res_overlap.returncode, 0)
            self.assertIn("< 10", res_overlap.stderr)


class TestDlpfcConverter(unittest.TestCase):
    def test_convert_h5ad_and_validate(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            raw_h5ad = tmp / "raw_dlpfc.h5ad"
            converted_h5ad = tmp / "converted.h5ad"
            validated_h5ad = tmp / "validated.h5ad"

            rng = np.random.default_rng(7)
            counts = sparse.csr_matrix(rng.integers(0, 15, size=(12, 14)).astype(np.int32))
            adata = ad.AnnData(
                X=counts,
                obs=pd.DataFrame({"layer_guess": ["Layer1"] * 6 + ["Layer2"] * 6}, index=[f"bc_{i}" for i in range(12)]),
                var=pd.DataFrame(index=[f"G{j}" for j in range(14)]),
            )
            adata.obsm["spatial"] = rng.uniform(10.0, 200.0, size=(12, 2)).astype(np.float64)
            adata.write_h5ad(raw_h5ad)

            res_conv = _run_cli(
                CONVERTER_SCRIPT,
                "--input",
                str(raw_h5ad),
                "--output",
                str(converted_h5ad),
                "--sample-id",
                "151673",
                "--slice-id",
                "1",
            )
            self.assertEqual(res_conv.returncode, 0, msg=res_conv.stderr)

            res_val = _run_cli(
                VALIDATE_SCRIPT,
                "--input",
                str(converted_h5ad),
                "--output",
                str(validated_h5ad),
            )
            self.assertEqual(res_val.returncode, 0, msg=res_val.stderr)

            out = ad.read_h5ad(validated_h5ad)
            self.assertTrue((out.obs["sample_id"] == "151673").all())
            self.assertTrue((out.obs["slice_id"] == 1).all())
            self.assertIn("ground_truth_domain", out.obs.columns)
            self.assertEqual(out.obsm["spatial"].dtype, np.float32)
            np.testing.assert_array_equal(counts.toarray(), out.X.toarray())

    def test_convert_visium_dir_and_validate(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            visium_dir = tmp / "visium_sample"
            mtx_dir = visium_dir / "filtered_feature_bc_matrix"
            spatial_dir = visium_dir / "spatial"
            mtx_dir.mkdir(parents=True)
            spatial_dir.mkdir(parents=True)

            n_spots, n_genes = 8, 12
            barcodes = [f"BARCODE_{i}-1" for i in range(n_spots)]
            genes = [f"GENE_{j}" for j in range(n_genes)]
            mat = sparse.coo_matrix(np.ones((n_genes, n_spots), dtype=np.int32) * 3)

            with gzip.open(mtx_dir / "matrix.mtx.gz", "wb") as f:
                scipy_io.mmwrite(f, mat)
            with gzip.open(mtx_dir / "barcodes.tsv.gz", "wt", encoding="utf-8") as f:
                for bc in barcodes:
                    f.write(f"{bc}\n")
            with gzip.open(mtx_dir / "features.tsv.gz", "wt", encoding="utf-8") as f:
                for j, g in enumerate(genes):
                    f.write(f"ENSG{j:05d}\t{g}\tGene Expression\n")

            positions = pd.DataFrame(
                {
                    0: barcodes,
                    1: [1] * n_spots,
                    2: list(range(n_spots)),
                    3: list(range(n_spots)),
                    4: [100 + i * 10 for i in range(n_spots)],
                    5: [200 + i * 10 for i in range(n_spots)],
                }
            )
            positions.to_csv(spatial_dir / "tissue_positions_list.csv", header=False, index=False)

            scalefactors = {
                "tissue_hires_scalef": 0.1,
                "tissue_lowres_scalef": 0.05,
                "fiducial_diameter_fullres": 100.0,
                "spot_diameter_fullres": 60.0,
            }
            (spatial_dir / "scalefactors_json.json").write_text(
                json.dumps(scalefactors), encoding="utf-8"
            )

            out_h5ad = tmp / "visium_omni_s.h5ad"
            validated_h5ad = tmp / "visium_validated.h5ad"

            res_conv = _run_cli(
                CONVERTER_SCRIPT,
                "--input",
                str(visium_dir),
                "--output",
                str(out_h5ad),
                "--sample-id",
                "visium_demo",
                "--slice-id",
                "2",
            )
            self.assertEqual(res_conv.returncode, 0, msg=res_conv.stderr)

            res_val = _run_cli(
                VALIDATE_SCRIPT,
                "--input",
                str(out_h5ad),
                "--output",
                str(validated_h5ad),
            )
            self.assertEqual(res_val.returncode, 0, msg=res_val.stderr)

            out = ad.read_h5ad(validated_h5ad)
            self.assertEqual(out.shape, (n_spots, n_genes))
            self.assertTrue((out.obs["sample_id"] == "visium_demo").all())
            self.assertTrue((out.obs["slice_id"] == 2).all())
            self.assertEqual(out.obsm["spatial"].shape, (n_spots, 2))
            self.assertEqual(out.obsm["spatial"].dtype, np.float32)

    def test_convert_visium_h5_via_scanpy_read_visium(self) -> None:
        import h5py
        from PIL import Image

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            visium_dir = tmp / "visium_h5_sample"
            spatial_dir = visium_dir / "spatial"
            spatial_dir.mkdir(parents=True)

            n_spots, n_genes = 6, 10
            barcodes = np.array([f"BC_{i}-1".encode("utf-8") for i in range(n_spots)])
            genes = np.array([f"Gene_{j}".encode("utf-8") for j in range(n_genes)])
            gene_ids = np.array([f"ENSG{j:05d}".encode("utf-8") for j in range(n_genes)])
            feat_types = np.array([b"Gene Expression"] * n_genes)

            csc = sparse.csc_matrix(np.full((n_genes, n_spots), 4, dtype=np.int32))
            with h5py.File(visium_dir / "filtered_feature_bc_matrix.h5", "w") as h5f:
                h5f.attrs["library_ids"] = np.array([b"demo_lib"])
                grp = h5f.create_group("matrix")
                grp.create_dataset("barcodes", data=barcodes)
                grp.create_dataset("data", data=csc.data)
                grp.create_dataset("indices", data=csc.indices)
                grp.create_dataset("indptr", data=csc.indptr)
                grp.create_dataset("shape", data=np.array(csc.shape, dtype=np.int64))
                fgrp = grp.create_group("features")
                fgrp.create_dataset("id", data=gene_ids)
                fgrp.create_dataset("name", data=genes)
                fgrp.create_dataset("feature_type", data=feat_types)
                fgrp.create_dataset("_all_tag_keys", data=np.array([b"genome"]))
                fgrp.create_dataset("genome", data=np.array([b"GRCh38"] * n_genes))

            positions = pd.DataFrame(
                {
                    0: [b.decode("utf-8") for b in barcodes],
                    1: [1] * n_spots,
                    2: list(range(n_spots)),
                    3: list(range(n_spots)),
                    4: [100 + i * 10 for i in range(n_spots)],
                    5: [200 + i * 10 for i in range(n_spots)],
                }
            )
            positions.to_csv(spatial_dir / "tissue_positions_list.csv", header=False, index=False)
            (spatial_dir / "scalefactors_json.json").write_text(
                json.dumps(
                    {
                        "tissue_hires_scalef": 0.1,
                        "tissue_lowres_scalef": 0.05,
                        "fiducial_diameter_fullres": 100.0,
                        "spot_diameter_fullres": 60.0,
                    }
                ),
                encoding="utf-8",
            )
            Image.new("RGB", (16, 16), color=(255, 255, 255)).save(
                spatial_dir / "tissue_hires_image.png"
            )
            Image.new("RGB", (8, 8), color=(255, 255, 255)).save(
                spatial_dir / "tissue_lowres_image.png"
            )

            out_h5ad = tmp / "visium_h5_omni_s.h5ad"
            validated_h5ad = tmp / "visium_h5_validated.h5ad"

            res_conv = _run_cli(
                CONVERTER_SCRIPT,
                "--input",
                str(visium_dir),
                "--output",
                str(out_h5ad),
                "--sample-id",
                "151673",
                "--slice-id",
                "1",
            )
            self.assertEqual(res_conv.returncode, 0, msg=res_conv.stderr)

            res_val = _run_cli(
                VALIDATE_SCRIPT,
                "--input",
                str(out_h5ad),
                "--output",
                str(validated_h5ad),
            )
            self.assertEqual(res_val.returncode, 0, msg=res_val.stderr)

            out = ad.read_h5ad(validated_h5ad)
            self.assertEqual(out.shape, (n_spots, n_genes))
            self.assertTrue((out.obs["sample_id"] == "151673").all())
            self.assertTrue((out.obs["slice_id"] == 1).all())
            self.assertEqual(out.obsm["spatial"].shape, (n_spots, 2))
            self.assertEqual(out.obsm["spatial"].dtype, np.float32)


if __name__ == "__main__":
    unittest.main()
