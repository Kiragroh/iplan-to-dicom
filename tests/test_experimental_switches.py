"""Opt-in experimental switches (IPLAN_DICOM_EXPERIMENTAL_454 / IPLAN_DICOM_EXPERIMENTAL_AKN).

Without the environment variables every guard must behave exactly as before; with them only the documented
relaxation applies and every other inconsistency still stops the conversion.
"""
import pytest
from pydicom.dataset import Dataset, FileMetaDataset
from pydicom.uid import ExplicitVRLittleEndian

from iplan_dicom.dose import read_stored_dose
from iplan_dicom.service import load_headers
from iplan_dicom.xbrain import FormatError
from test_dose import beam, source_plan
from test_identity import native_images  # noqa: F401  (fixture)


def test_iplan_454_dose_requires_explicit_opt_in(tmp_path, monkeypatch):
    item = beam(tmp_path / "beam", [.1, .2], 10)
    plan = source_plan(tmp_path, [item])
    node = item.source.find("AlgoDoseData")
    node.set("productName", "iPlan RT Dose 4.5.4")
    node.set("buildNumber", "133")
    monkeypatch.delenv("IPLAN_DICOM_EXPERIMENTAL_454", raising=False)
    with pytest.raises(FormatError, match="software version"):
        read_stored_dose(plan, tmp_path)
    monkeypatch.setenv("IPLAN_DICOM_EXPERIMENTAL_454", "1")
    assert read_stored_dose(plan, tmp_path).beam_count == 1
    node.set("buildNumber", "999")   # other builds stay rejected
    with pytest.raises(FormatError, match="software version"):
        read_stored_dose(plan, tmp_path)


def test_spelling_variants_need_opt_in_and_exact_birth_date_and_sex(native_images, monkeypatch):  # noqa: F811
    graph, ct, mr = native_images
    for h in ct.headers:
        h.PatientName = "Sünthetik^Person"
    mr.headers[0].PatientName = mr.headers[1].PatientName = "SUENTHETIK^PERSON"
    monkeypatch.delenv("IPLAN_DICOM_EXPERIMENTAL_AKN", raising=False)
    with pytest.raises(FormatError, match="identity review required"):
        graph.reconcile(mr, ct)
    monkeypatch.setenv("IPLAN_DICOM_EXPERIMENTAL_AKN", "1")
    assert graph.reconcile(mr, ct).headers[0].PatientID == "CT-ID"
    mr.headers[1].PatientBirthDate = "20000102"
    with pytest.raises(FormatError, match="identity review required"):
        graph.reconcile(mr, ct)


def test_other_surname_still_stops_with_opt_in(native_images, monkeypatch):  # noqa: F811
    graph, ct, mr = native_images
    monkeypatch.setenv("IPLAN_DICOM_EXPERIMENTAL_AKN", "1")
    mr.headers[1].PatientName = "Other^Person"
    with pytest.raises(FormatError, match="identity review required"):
        graph.reconcile(mr, ct)


def _dicom(path, uid, extra=""):
    ds = Dataset()
    ds.SOPInstanceUID = uid
    ds.SOPClassUID = "1.2.840.10008.5.1.4.1.1.2"
    ds.Modality = "CT"
    ds.SeriesDescription = extra
    ds.file_meta = FileMetaDataset()
    ds.file_meta.TransferSyntaxUID = ExplicitVRLittleEndian
    ds.file_meta.MediaStorageSOPClassUID = ds.SOPClassUID
    ds.file_meta.MediaStorageSOPInstanceUID = uid
    try:
        ds.save_as(path, enforce_file_format=True)        # pydicom 3
    except TypeError:
        ds.save_as(path, write_like_original=False)       # pydicom 2.4


def test_byte_identical_duplicate_sop_files_are_merged_only_with_opt_in(tmp_path, monkeypatch):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    _dicom(tmp_path / "a" / "x.dcm", "1.2.3.4")
    (tmp_path / "b" / "x.dcm").write_bytes((tmp_path / "a" / "x.dcm").read_bytes())
    monkeypatch.delenv("IPLAN_DICOM_EXPERIMENTAL_AKN", raising=False)
    with pytest.raises(FormatError, match="Duplicate original image identifiers"):
        load_headers(tmp_path)
    monkeypatch.setenv("IPLAN_DICOM_EXPERIMENTAL_AKN", "1")
    assert list(load_headers(tmp_path)) == ["1.2.3.4"]
    _dicom(tmp_path / "b" / "x.dcm", "1.2.3.4", extra="different content")
    with pytest.raises(FormatError, match="Duplicate original image identifiers"):
        load_headers(tmp_path)
