"""Tests for the dataset and publication claim checker (METHODOLOGY rules 16 and 17).

This tool caught `GSE157398` being called "bulk ATAC" in the one document linked outside the
project, and it had no tests. Network calls are replaced by injected values, so the tests are
hermetic and run in CI like any other.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import granska_citat as gc  # noqa: E402

GEO_ENKELCELL = {
    "series_title": ("Mapping the regulatory landscape of auditory hair cells from single "
                     "cell multi-omics data"),
    "pubmed": ["33837132"],
    "library_strategy": ["ATAC-seq", "RNA-Seq"],
    "sample_titles": ["Cochlea-scRNAseq-Apex", "Cochlea-scATACseq-Apex"],
    "n_samples": 4,
}
GEO_BULK = {
    "series_title": "Enhancer decommissioning during inner ear maturation",
    "pubmed": [],
    "library_strategy": ["ATAC-seq"],
    "sample_titles": ["P1_SC_rep1", "P1_HC_rep1"],
    "n_samples": 16,
}
PUBMED = {"title": "Mapping the regulatory landscape of auditory hair cells from "
                   "single-cell multi-omics data",
          "journal": "Genome research", "pubdate": "2021 Oct", "author": "Wang S"}


def _koppla(monkeypatch, geo, pubmed=PUBMED):
    monkeypatch.setattr(gc, "geo_fakta", lambda acc: geo)
    monkeypatch.setattr(gc, "pubmed_fakta", lambda pmid: pubmed)


# --- the word patterns -----------------------------------------------------

def test_bulk_ordet_kanns_igen():
    assert gc.BULK_ORD.search("External bulk ATAC (GSE157398)")
    assert not gc.BULK_ORD.search("External scATAC (GSE157398)")


def test_enkelcellsord_kanns_igen():
    for s in ("scATAC", "single-cell", "single cell", "snATAC", "10x", "multiome"):
        assert gc.SC_ORD.search(f"a {s} b"), s


# --- the contradiction that actually happened ------------------------------

def test_bulk_mot_enkelcell_fangas(tmp_path, monkeypatch, capsys):
    _koppla(monkeypatch, GEO_ENKELCELL)
    d = tmp_path / "brief.md"
    d.write_text("- External bulk ATAC (GSE157398): frozen planb rho = 0.459.")
    assert gc.granska(d, tyst=True) == 1
    assert "bulk" in capsys.readouterr().out


def test_rattad_formulering_passerar(tmp_path, monkeypatch):
    _koppla(monkeypatch, GEO_ENKELCELL)
    d = tmp_path / "brief.md"
    d.write_text("- External scATAC (GSE157398; 1,367 cells): rho = 0.459.")
    assert gc.granska(d, tyst=True) == 0


def test_bulk_ar_inget_problem_nar_geo_visar_bulk(tmp_path, monkeypatch):
    _koppla(monkeypatch, GEO_BULK)
    d = tmp_path / "x.md"
    d.write_text("- Held-out chr6/chr18 (GSE150010 bulk ATAC): rho = 0.408.")
    assert gc.granska(d, tyst=True) == 0


def test_bulk_langt_fran_accessionen_raknas_inte(tmp_path, monkeypatch):
    """The word must be near the accession, or every mention of bulk anywhere would fire."""
    _koppla(monkeypatch, GEO_ENKELCELL)
    d = tmp_path / "x.md"
    d.write_text("GSE157398 is single cell.\n\n" + "filler. " * 40 + "\nWe also used bulk data.")
    assert gc.granska(d, tyst=True) == 0


# --- series title against paper title --------------------------------------

def test_skild_serietitel_och_artikeltitel_varnar(tmp_path, monkeypatch, capsys):
    geo = dict(GEO_ENKELCELL)
    geo["series_title"] = "Comparative transcriptomic and epigenomic analysis"
    _koppla(monkeypatch, geo, {"title": "Gene regulatory networks controlling vertebrate "
                                        "retinal regeneration",
                               "journal": "Science", "pubdate": "2020", "author": "Hoang T"})
    d = tmp_path / "x.md"
    d.write_text("We used GSE157398 here.")
    gc.granska(d, tyst=False)
    assert "far inte bytas ut" in capsys.readouterr().out


def test_samma_titel_varnar_inte(tmp_path, monkeypatch, capsys):
    _koppla(monkeypatch, GEO_ENKELCELL,
            {"title": GEO_ENKELCELL["series_title"], "journal": "J", "pubdate": "2021",
             "author": "A"})
    d = tmp_path / "x.md"
    d.write_text("We used GSE157398 here.")
    gc.granska(d, tyst=False)
    assert "far inte bytas ut" not in capsys.readouterr().out


# --- extraction and failure handling ---------------------------------------

def test_dokument_utan_accession_eller_pmid(tmp_path, monkeypatch):
    _koppla(monkeypatch, GEO_ENKELCELL)
    d = tmp_path / "x.md"
    d.write_text("Ingen datamangd namns alls.")
    assert gc.granska(d, tyst=True) == 0


def test_pmid_plockas_upp(tmp_path, monkeypatch, capsys):
    _koppla(monkeypatch, GEO_BULK)
    d = tmp_path / "x.md"
    d.write_text("See PMID 33837132 for the method.")
    gc.granska(d, tyst=False)
    assert "Wang S" in capsys.readouterr().out


def test_geo_som_inte_kan_hamtas_rapporteras(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(gc, "geo_fakta", lambda acc: None)
    d = tmp_path / "x.md"
    d.write_text("GSE999999 saknas.")
    gc.granska(d, tyst=True)
    assert "kunde inte hamtas" in capsys.readouterr().out
