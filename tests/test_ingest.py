# This file is part of obs_base.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (https://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

import json
import os
import pickle
import shutil
import tempfile
import unittest
import unittest.mock

import lsst.daf.butler.tests as butlerTests
from lsst.daf.butler import Butler, Config, DataCoordinate, Registry
from lsst.daf.butler.registry import ConflictingDefinitionError
from lsst.obs.base import RawIngestTask
from lsst.obs.base.ingest import InconsistentExposureError
from lsst.obs.base.ingest_tests import IngestTestBase
from lsst.obs.base.instrument_tests import DummyCam
from lsst.resources import ResourcePath
from lsst.utils.introspection import get_full_type_name

TESTDIR = os.path.abspath(os.path.dirname(__file__))
INGESTDIR = os.path.join(TESTDIR, "data", "ingest")


class RawIngestTestCase(IngestTestBase, unittest.TestCase):
    """Test ingest using JSON sidecar files."""

    ingestDatasetTypeName = "raw_dict"
    rawIngestTask = get_full_type_name(RawIngestTask)
    curatedCalibrationDatasetTypes = ("testCalib",)
    ingestDir = TESTDIR
    instrumentClassName = "lsst.obs.base.instrument_tests.DummyCam"
    file = os.path.join(INGESTDIR, "sidecar_data", "dataset_1.yaml")
    dataIds = [{"instrument": "DummyCam", "exposure": 100, "detector": 0}]
    seed_config = os.path.join(TESTDIR, "data", "curated", "seed.yaml")

    @property
    def visits(self):
        with Butler.from_config(self.root, collections=[self.outputRun]) as butler:
            return {
                DataCoordinate.standardize(instrument="DummyCam", visit=100, universe=butler.dimensions): [
                    DataCoordinate.standardize(
                        instrument="DummyCam", exposure=100, universe=butler.dimensions
                    )
                ]
            }

    def testWriteCuratedCalibrations(self):
        # Inject the "data package" location.
        DummyCam.dataPackageDir = os.path.join(TESTDIR, "data", "curated")
        return super().testWriteCuratedCalibrations()

    def _check_obscore(self, registry: Registry, has_visits: bool) -> None:
        # Docstring inherited from base class.
        assert registry.obsCoreTableManager is not None
        with registry.obsCoreTableManager.query(lsst_run=self.outputRun) as result:
            rows = list(result)
            self.assertEqual(len(rows), 1)
            row = rows[0]

            # No spatial information until visits are defined
            if not has_visits:
                self.assertIsNone(row.s_ra)
                self.assertIsNone(row.s_dec)
                self.assertIsNone(row.s_fov)
                self.assertIsNone(row.s_region)
            else:
                self.assertIsNotNone(row.s_ra)
                self.assertIsNotNone(row.s_dec)
                self.assertIsNotNone(row.s_fov)
                self.assertRegex(row.s_region, "POLYGON ICRS .*")


class RawIngestImpliedIndexTestCase(RawIngestTestCase):
    """Test ingest using JSON index files."""

    file = os.path.join(INGESTDIR, "indexed_data", "dataset_1.yaml")


class RawIngestEdgeCaseTestCase(unittest.TestCase):
    """Test ingest using non-standard approaches including failures.

    Must create a new butler for each test because dimension records are
    globals.
    """

    def setUp(self):
        butlerConfig = """
datastore:
  # Want to ingest real files so can't use in-memory datastore
  cls: lsst.daf.butler.datastores.fileDatastore.FileDatastore
"""
        self.root = tempfile.mkdtemp(dir=TESTDIR)
        self.creatorButler = butlerTests.makeTestRepo(self.root, {}, config=Config.fromYaml(butlerConfig))
        self.enterContext(self.creatorButler)
        DummyCam().register(self.creatorButler.registry)

        self.butler = butlerTests.makeTestCollection(self.creatorButler, uniqueId=self.id())
        self.enterContext(self.butler)
        self.outputRun = self.butler.run

        config = RawIngestTask.ConfigClass()
        self.task = RawIngestTask(config=config, butler=self.butler)

        # Different test files.
        self.bad_metadata_file = os.path.join(TESTDIR, "data", "small.fits")
        self.good_file = os.path.join(INGESTDIR, "sidecar_data", "dataset_2.yaml")
        self.bad_instrument_file = os.path.join(TESTDIR, "data", "calexp.fits")

    def tearDown(self):
        if self.root is not None:
            shutil.rmtree(self.root, ignore_errors=True)

    def testSimpleIngest(self):
        # Use the default per-instrument run for this.
        self.task.run([self.good_file])
        datasets = list(self.butler.registry.queryDatasets("raw_dict", collections="DummyCam/raw/all"))
        self.assertEqual(len(datasets), 1)
        self.assertGreater(self.task.metrics.time_for_ingest, 0.0)

        # Now parallelized.
        files = [self.good_file, os.path.join(INGESTDIR, "sidecar_data", "dataset_1.yaml")]
        self.task.run(files, num_workers=2, run=self.outputRun)
        datasets = list(self.butler.registry.queryDatasets("raw_dict", collections=self.outputRun))
        self.assertEqual(len(datasets), 2)

    def testTimeStampWarning(self):
        # Now ingest a dataset which should generate a warning because of
        # the end time being before the begin time.
        files = [os.path.join(INGESTDIR, "sidecar_data", "dataset_end.yaml")]
        with self.assertLogs("lsst.obs.base._instrument", level="WARNING") as cm:
            self.task.run(files, run=self.outputRun)

        self.assertIn("has end time before begin time", cm.output[0])
        records = list(
            self.butler.registry.queryDimensionRecords(
                "exposure",
                where="exposure = exp AND instrument = inst",
                bind={"exp": 3000, "inst": "DummyCam"},
            )
        )
        record = records[0]
        timespan = record.timespan
        self.assertEqual(timespan.begin.isot, timespan.end.isot)

    def testExplicitIndex(self):
        files = [os.path.join(INGESTDIR, "indexed_data", "_index.json")]
        self.task.run(files, run=self.outputRun)

        datasets = list(self.butler.registry.queryDatasets("raw_dict", collections=self.outputRun))
        self.assertEqual(len(datasets), 2)

        # Try again with an explicit index and a file that is in that index.
        files.append(os.path.join(INGESTDIR, "indexed_data", "dataset_2.yaml"))
        new_run = self.outputRun + "b"
        self.task.run(files, run=new_run)

        datasets = list(self.butler.registry.queryDatasets("raw_dict", collections=self.outputRun))
        self.assertEqual(len(datasets), 2)

        # Now with two index files that point to the same files.
        # Look for the warning from duplication.
        files = [
            os.path.join(INGESTDIR, "indexed_data", "_index.json"),
            os.path.join(INGESTDIR, "indexed_data", "translated_subdir", "_index.json"),
        ]
        new_run = self.outputRun + "c"

        with self.assertLogs(level="WARNING") as cm:
            self.task.run(files, run=new_run)
        self.assertIn("already specified in an index file, ignoring content", cm.output[0])

        datasets = list(self.butler.registry.queryDatasets("raw_dict", collections=self.outputRun))
        self.assertEqual(len(datasets), 2)

        # Again with an index file of metadata and one of translated.
        # Translated should win.
        # Put the metadata one first to test that order is preserved.
        files = [
            os.path.join(INGESTDIR, "indexed_data", "metadata_subdir", "_index.json"),
            os.path.join(INGESTDIR, "indexed_data", "_index.json"),
        ]
        new_run = self.outputRun + "d"
        with self.assertLogs(level="WARNING") as cm:
            self.task.run(files, run=new_run)
        self.assertIn("already specified in an index file but overriding", cm.output[0])

        # Reversing the order should change the warning.
        # Again with an index file of metadata and one of translated.
        # Translated should win.
        # Put the metadata one first to test that order is preserved.
        files = [
            os.path.join(INGESTDIR, "indexed_data", "_index.json"),
            os.path.join(INGESTDIR, "indexed_data", "metadata_subdir", "_index.json"),
        ]

        new_run = self.outputRun + "e"
        with self.assertLogs(level="WARNING") as cm:
            self.task.run(files, run=new_run)
        self.assertIn("already specified in an index file, ignoring", cm.output[0])

        # Bad index file.
        files = [os.path.join(INGESTDIR, "indexed_data", "bad_index", "_index.json")]
        with self.assertRaises(RuntimeError):
            self.task.run(files, run=self.outputRun)

        # Bad index file due to bad instrument.
        files = [os.path.join(INGESTDIR, "indexed_data", "bad_instrument", "_index.json")]
        with self.assertLogs(level="WARNING") as cm:
            with self.assertRaises(RuntimeError):
                self.task.run(files, run=self.outputRun)
        self.assertIn("Instrument HSC for file", cm.output[0])

    def testBadExposure(self):
        """Test that bad exposures trigger the correct failure modes.

        This is the only test that uses the bad definition of dataset 4
        because exposure definitions are defined globally in a butler registry.
        """
        # Ingest 3 files. 2 of them will implicitly find an index and one
        # will use a sidecar.
        files = [os.path.join(INGESTDIR, "indexed_data", f"dataset_{n}.yaml") for n in (1, 2, 3)]
        new_run = self.outputRun
        self.task.run(files, run=new_run)

        datasets = list(self.butler.registry.queryDatasets("raw_dict", collections=new_run))
        self.assertEqual(len(datasets), 3)

        # Test fail fast.
        self.task.config.failFast = True

        # Ingest files with conflicting exposure definitions.
        # Ingest 3 files. One of them will implicitly find an index and one
        # will use a sidecar. The 3rd will fail due to exposure conflict.
        files = [os.path.join(INGESTDIR, "indexed_data", f"dataset_{n}.yaml") for n in (1, 3, 4)]
        new_run = self.outputRun + "_bad_exposure"
        with self.assertRaises(ConflictingDefinitionError):
            self.task.run(files, run=new_run)

    def _make_tmp_dir(self):
        """Create a temporary directory that is removed at the end of the
        test.

        Returns
        -------
        tmp_dir : `str`
            Path to the directory.
        """
        tmp_dir = tempfile.mkdtemp(dir=TESTDIR)
        self.addCleanup(shutil.rmtree, tmp_dir, ignore_errors=True)
        return tmp_dir

    def _make_exposure_files(self, tmp_dir, exposure_id, overrides=None):
        """Write two raw files with sidecar metadata for a single exposure.

        Parameters
        ----------
        tmp_dir : `str`
            Directory to write the files.
        exposure_id : `int`
            Exposure ID to use. The observation ID, group, and visit are
            derived from this.
        overrides : `dict` [`str`, `typing.Any`] or `None`, optional
            Metadata to change in the sidecar file of the second file.

        Returns
        -------
        files : `list` [`str`]
            The two raw files, for detectors 0 and 1.
        """
        with open(os.path.join(INGESTDIR, "sidecar_data", "dataset_1.json")) as fh:
            metadata = json.load(fh)
        metadata["observation_id"] = f"DummyDataset_{exposure_id}"
        metadata["observation_counter"] = exposure_id
        metadata["exposure_id"] = exposure_id
        metadata["exposure_group"] = str(exposure_id)
        metadata["visit_id"] = exposure_id
        files = []
        for detector in (0, 1):
            file_metadata = dict(metadata)
            file_metadata["detector_num"] = detector
            if detector == 1 and overrides:
                file_metadata.update(overrides)
            raw_filename = os.path.join(tmp_dir, f"dataset_{exposure_id}_{detector}.yaml")
            shutil.copy(self.good_file, raw_filename)
            with open(os.path.splitext(raw_filename)[0] + ".json", "w") as fh:
                json.dump(file_metadata, fh)
            files.append(raw_filename)
        return files

    def testConsistentExposure(self):
        """Test that multiple files from one exposure can be ingested."""
        tmp_dir = self._make_tmp_dir()
        files = self._make_exposure_files(tmp_dir, 700)
        self.task.config.failFast = True
        self.task.run(files, run=self.outputRun)
        datasets = list(self.butler.registry.queryDatasets("raw_dict", collections=self.outputRun))
        self.assertEqual(len(datasets), 2)

    def testInconsistentExposure(self):
        """Test that files from one exposure with differing exposure metadata
        are not ingested.
        """
        tmp_dir = self._make_tmp_dir()
        files = self._make_exposure_files(
            tmp_dir, 710, overrides={"exposure_time": 60.0, "exposure_time_requested": 60.0}
        )
        self.task.config.failFast = True
        with self.assertRaises(InconsistentExposureError) as cm:
            self.task.run(files, run=self.outputRun)
        self.assertIn("exposure_time", str(cm.exception))
        self.assertIn("DummyDataset_710", str(cm.exception))
        self.assertIn("The 2 datasets for exposure", str(cm.exception))
        self.assertIn("60.0 (1 dataset)", str(cm.exception))
        self.assertEqual(
            list(self.butler.registry.queryDimensionRecords("exposure", instrument="DummyCam", exposure=710)),
            [],
        )

    def testConsistentExposureNaN(self):
        """Test that NaN values are treated as equal when checking that the
        files in an exposure are consistent.
        """
        tmp_dir = self._make_tmp_dir()
        files = self._make_exposure_files(tmp_dir, 715)
        self._modify_sidecars(files, {"dark_time": float("nan")})
        (exposure,) = self.task.prep([ResourcePath(f) for f in files])[0]
        self.task.checkExposureConsistency(exposure)

        # A NaN is still different from a number.
        files = self._make_exposure_files(tmp_dir, 717, overrides={"dark_time": float("nan")})
        (exposure,) = self.task.prep([ResourcePath(f) for f in files])[0]
        with self.assertRaises(InconsistentExposureError) as cm:
            self.task.checkExposureConsistency(exposure)
        self.assertIn("exposure.dark_time: 30.0 (1 dataset), nan (1 dataset)", str(cm.exception))

    def testInconsistentExposureIndex(self):
        """Test that files described by an index file are checked for
        consistency.
        """
        tmp_dir = self._make_tmp_dir()
        files = self._make_exposure_files(
            tmp_dir, 716, overrides={"exposure_time": 60.0, "exposure_time_requested": 60.0}
        )
        # Convert the sidecar files to a single index file.
        metadata = {}
        for f in files:
            sidecar = os.path.splitext(f)[0] + ".json"
            with open(sidecar) as fh:
                metadata[os.path.basename(f)] = json.load(fh)
            os.remove(sidecar)
        first, second = metadata.values()
        common = {k: v for k, v in first.items() if k != "__CONTENT__" and second.get(k) == v}
        index = {"__CONTENT__": "translated", "__COMMON__": common}
        for name, content in metadata.items():
            index[name] = {k: v for k, v in content.items() if k != "__CONTENT__" and k not in common}
        with open(os.path.join(tmp_dir, "_index.json"), "w") as fh:
            json.dump(index, fh)

        self.task.config.failFast = True
        with self.assertRaises(InconsistentExposureError):
            self.task.run([tmp_dir], run=self.outputRun, file_filter=r"\.yaml$")

    def testInconsistentDependencyRecord(self):
        """Test that files from one exposure that differ in a dimension
        record the exposure depends on are not ingested.
        """
        tmp_dir = self._make_tmp_dir()
        files = self._make_exposure_files(tmp_dir, 720, overrides={"exposure_group": "other"})
        self.task.config.failFast = True
        with self.assertRaises(InconsistentExposureError):
            self.task.run(files, run=self.outputRun)

    def testInconsistentExposureNoFailFast(self):
        """Test that an inconsistent exposure does not prevent other
        exposures from being ingested.
        """
        tmp_dir = self._make_tmp_dir()
        bad = self._make_exposure_files(
            tmp_dir, 730, overrides={"exposure_time": 60.0, "exposure_time_requested": 60.0}
        )
        good = self._make_exposure_files(tmp_dir, 740)
        failures = []
        task = RawIngestTask(
            config=RawIngestTask.ConfigClass(),
            butler=self.butler,
            on_ingest_failure=lambda exposure, exc: failures.append(exc),
        )
        with self.assertRaises(RuntimeError):
            task.run(bad + good, run=self.outputRun)
        self.assertEqual(len(failures), 1)
        self.assertIsInstance(failures[0], InconsistentExposureError)
        datasets = list(self.butler.registry.queryDatasets("raw_dict", collections=self.outputRun))
        self.assertEqual({ref.dataId["exposure"] for ref in datasets}, {740})

    def _modify_sidecars(self, files, changes):
        """Modify the sidecar metadata of the given raw files.

        Parameters
        ----------
        files : `list` [`str`]
            The raw files.
        changes : `dict` [`str`, `typing.Any`]
            Metadata to change in every sidecar file.
        """
        for f in files:
            sidecar = os.path.splitext(f)[0] + ".json"
            with open(sidecar) as fh:
                metadata = json.load(fh)
            metadata.update(changes)
            with open(sidecar, "w") as fh:
                json.dump(metadata, fh)

    def _check_bypass(self, exposure_id, changes, dimension):
        """Check that an exposure whose metadata has changed since it was
        ingested can only be ingested again if the dimension check is
        bypassed.

        Parameters
        ----------
        exposure_id : `int`
            Exposure ID to use.
        changes : `dict` [`str`, `typing.Any`]
            Metadata to change in every file after the first ingest.
        dimension : `str`
            Name of the dimension whose record is expected to differ.
        """
        tmp_dir = self._make_tmp_dir()
        files = self._make_exposure_files(tmp_dir, exposure_id)
        self.task.config.failFast = True
        self.task.run(files, run=self.outputRun)
        (record1,) = self.butler.registry.queryDimensionRecords(
            "exposure", instrument="DummyCam", exposure=exposure_id
        )

        # Change the metadata of both files consistently.
        self._modify_sidecars(files, changes)

        with self.assertRaises(ConflictingDefinitionError):
            self.task.run(files, run=self.outputRun, skip_existing_exposures=True)

        records = []
        task = RawIngestTask(
            config=RawIngestTask.ConfigClass(failFast=True),
            butler=self.butler,
            on_exposure_record=records.append,
        )
        with self.assertLogs("lsst", level="INFO") as cm:
            task.run(files, run=self.outputRun, skip_existing_exposures=True, bypass_dimension_check=True)
        self.assertIn(
            f"Keeping existing {dimension} record for exposure DummyCam:DummyDataset_{exposure_id}",
            "\n".join(cm.output),
        )
        self.assertEqual(records, [])
        (record2,) = self.butler.registry.queryDimensionRecords(
            "exposure", instrument="DummyCam", exposure=exposure_id
        )
        self.assertEqual(record2, record1)

    def testBypassDimensionCheck(self):
        """Test that a changed exposure record can be bypassed."""
        self._check_bypass(750, {"exposure_time": 60.0, "exposure_time_requested": 60.0}, "exposure")

    def testBypassDimensionCheckDependencyRecord(self):
        """Test that a changed dependency record can be bypassed."""
        self._check_bypass(755, {"observing_day_offset": 3600.0}, "day_obs")

    def testBypassDimensionCheckSkipIngest(self):
        """Test that the dimension check can be bypassed when only the
        records are being processed.
        """
        tmp_dir = self._make_tmp_dir()
        files = self._make_exposure_files(tmp_dir, 757)
        self.task.config.failFast = True
        self.task.run(files, run=self.outputRun)
        (record1,) = self.butler.registry.queryDimensionRecords(
            "exposure", instrument="DummyCam", exposure=757
        )
        self._modify_sidecars(files, {"exposure_time": 60.0, "exposure_time_requested": 60.0})
        with self.assertRaises(ConflictingDefinitionError):
            self.task.run(files, run=self.outputRun, skip_ingest=True)
        self.task.run(files, run=self.outputRun, skip_ingest=True, bypass_dimension_check=True)
        (record2,) = self.butler.registry.queryDimensionRecords(
            "exposure", instrument="DummyCam", exposure=757
        )
        self.assertEqual(record2, record1)

    def testBypassDimensionCheckNewExposure(self):
        """Test that bypassing the dimension check still allows new
        exposures to be defined.
        """
        tmp_dir = self._make_tmp_dir()
        files = self._make_exposure_files(tmp_dir, 760)
        self.task.config.failFast = True
        self.task.run(files, run=self.outputRun, bypass_dimension_check=True)
        datasets = list(self.butler.registry.queryDatasets("raw_dict", collections=self.outputRun))
        self.assertEqual(len(datasets), 2)

    def testBypassDimensionCheckInconsistent(self):
        """Test that bypassing the dimension check does not allow
        inconsistent files to be ingested.
        """
        tmp_dir = self._make_tmp_dir()
        files = self._make_exposure_files(
            tmp_dir, 770, overrides={"exposure_time": 60.0, "exposure_time_requested": 60.0}
        )
        self.task.config.failFast = True
        with self.assertRaises(InconsistentExposureError):
            self.task.run(files, run=self.outputRun, bypass_dimension_check=True)

    def testBypassDimensionCheckWithUpdate(self):
        """Test that bypassing the dimension check can not be combined
        with updating the records.
        """
        with self.assertRaises(ValueError):
            self.task.run([], run=self.outputRun, bypass_dimension_check=True, update_exposure_records=True)

    def testBypassDimensionCheckWithUpdateIngestFiles(self):
        """Test that ingesting a group of files directly does not allow
        the dimension check to be bypassed whilst updating the records.
        """
        with self.assertRaises(ValueError):
            self.task.ingestFiles(
                [], run=self.outputRun, bypass_dimension_check=True, update_exposure_records=True
            )

    def testInconsistentExposureAcrossDirectories(self):
        """Test that files for one exposure that are found in different
        directories must be consistent, even if the dimension check is
        bypassed.
        """
        dir1 = self._make_tmp_dir()
        dir2 = self._make_tmp_dir()
        files = self._make_exposure_files(
            dir1, 790, overrides={"exposure_time": 60.0, "exposure_time_requested": 60.0}
        )
        # Move the files for the second detector to the other directory.
        for ext in (".yaml", ".json"):
            shutil.move(os.path.splitext(files[1])[0] + ext, dir2)
        self.task.config.failFast = True
        for bypass in (True, False):
            with self.subTest(bypass=bypass), self.assertRaises(InconsistentExposureError):
                self.task.run(
                    [dir1, dir2],
                    run=self.outputRun,
                    file_filter=r"\.yaml$",
                    bypass_dimension_check=bypass,
                    skip_existing_exposures=True,
                )
            datasets = list(self.butler.registry.queryDatasets("raw_dict", collections=self.outputRun))
            self.assertEqual({ref.dataId["detector"] for ref in datasets}, {0})

    def testBypassDimensionCheckOtherErrors(self):
        """Test that bypassing the dimension check only bypasses
        conflicting definitions.
        """
        tmp_dir = self._make_tmp_dir()
        files = self._make_exposure_files(tmp_dir, 780)
        self.task.config.failFast = True
        with (
            unittest.mock.patch.object(
                type(self.butler.registry), "syncDimensionData", side_effect=RuntimeError("database problem")
            ),
            self.assertRaisesRegex(RuntimeError, "database problem"),
        ):
            self.task.run(files, run=self.outputRun, bypass_dimension_check=True)

    def testBadFile(self):
        """Try to ingest a bad file."""
        files = [self.bad_metadata_file]

        with self.assertRaises(RuntimeError) as cm:
            # Default is to raise an error at the end.
            self.task.run(files, run=self.outputRun)
        self.assertIn("Some failures", str(cm.exception))

        # Including a good file will result in ingest working but still
        # raises (we might want to move this to solely happen in the
        # command line invocation).
        files.append(self.good_file)

        # Also include a file with unknown instrument.
        files.append(self.bad_instrument_file)

        with self.assertRaises(RuntimeError):
            self.task.run(files, run=self.outputRun)
        datasets = list(self.butler.registry.queryDatasets("raw_dict", collections=self.outputRun))
        self.assertEqual(len(datasets), 1)

        # Fail fast will trigger a run time error with different text.
        # Use a different output run to be sure we are not failing because
        # of the attempt to ingest twice.
        self.task.config.failFast = True
        new_run = self.outputRun + "b"
        with self.assertRaises(RuntimeError) as cm:
            self.task.run([self.bad_metadata_file, self.good_file], run=new_run)
        self.assertIn("Problem extracting metadata", str(cm.exception))

        # Attempt to ingest good file again -- this will fail for a different
        # reason than failed metadata extraction.
        with self.assertRaises(ConflictingDefinitionError):
            self.task.run([self.good_file], run=self.outputRun)

        # Ingest a file with good metadata but unknown instrument.
        with self.assertRaises(RuntimeError) as cm:
            self.task.run([self.bad_instrument_file], run=self.outputRun)
        self.assertIn("Instrument HSC", str(cm.exception))

        # Ingest of a metadata index file that will fail translation.
        with self.assertRaises(RuntimeError) as cm:
            self.task.run([os.path.join(INGESTDIR, "indexed_data", "metadata_subdir", "_index.json")])
        self.assertIn("Problem extracting metadata", str(cm.exception))

        # Ingest of a bad index file.
        with self.assertRaises(RuntimeError) as cm:
            self.task.run([os.path.join(INGESTDIR, "indexed_data", "bad_index", "_index.json")])
        self.assertIn("Problem reading index file", str(cm.exception))

        # Ingest of an implied bad index file.
        with self.assertRaises(RuntimeError) as cm:
            self.task.run([os.path.join(INGESTDIR, "indexed_data", "bad_implied", "dataset_2.yaml")])

    def testCallbacks(self):
        """Test the callbacks for failures."""
        # Define the callbacks.
        metadata_failures = []
        successes = []
        ingest_failures = []
        records = []

        def on_metadata_failure(filename, exc):
            metadata_failures.append(filename)

        def on_success(datasets):
            successes.append(datasets)

        def on_exposure_record(record):
            records.append(record)

        def on_ingest_failure(exposure, exc):
            ingest_failures.append(exposure)

        # Need our own task instance
        config = RawIngestTask.ConfigClass()
        self.task = RawIngestTask(
            config=config,
            butler=self.butler,
            on_metadata_failure=on_metadata_failure,
            on_success=on_success,
            on_exposure_record=on_exposure_record,
            on_ingest_failure=on_ingest_failure,
        )

        files = [self.good_file, self.bad_metadata_file, self.bad_instrument_file]

        with self.assertRaises(RuntimeError):
            self.task.run(files, run=self.outputRun)

        self.assertEqual(len(successes), 1)
        self.assertEqual(len(records), 1)
        self.assertEqual(len(metadata_failures), 2)
        self.assertEqual(len(ingest_failures), 0)

        # Try the good one a second time.
        with self.assertRaises(RuntimeError):
            self.task.run([self.good_file], run=self.outputRun)

        self.assertEqual(len(successes), 1)
        self.assertEqual(len(ingest_failures), 1)

        # An index file with metadata that won't translate.
        metadata_failures[:] = []
        files = [os.path.join(INGESTDIR, "indexed_data", "metadata_subdir", "_index.json")]
        with self.assertRaises(RuntimeError):
            self.task.run(files, run=self.outputRun)
        self.assertEqual(len(metadata_failures), 2)

        # Bad index file.
        metadata_failures[:] = []
        files = [os.path.join(INGESTDIR, "indexed_data", "bad_index", "_index.json")]
        with self.assertRaises(RuntimeError):
            self.task.run(files, run=self.outputRun)
        self.assertEqual(len(metadata_failures), 1)

        # Ingest two files that have conflicting exposure metadata.
        ingest_failures[:] = []
        successes[:] = []
        # Ingest 4 files. 2 of them will implicitly find an index and one
        # will use a sidecar. The 4th will fail due to exposure conflict.
        files = [os.path.join(INGESTDIR, "indexed_data", f"dataset_{n}.yaml") for n in (1, 2, 3, 4)]
        new_run = self.outputRun + "_fail"
        with self.assertRaises(RuntimeError):
            self.task.run(files, run=new_run)
        self.assertEqual(len(ingest_failures), 1)
        self.assertEqual(len(successes), 3)

    def testSkipExistingExposures(self):
        """Test that skip_existing_exposures=True avoids exceptions from trying
        to ingest the same file twice.

        Notes
        -----
        This option also prevents not-ingested-yet raws from being ingested
        when exposure already exists, but that's (A) hard to test given the
        test data we have now and (B) not really ideal behavior, just behavior
        we can live with in order to have a way to avoid keep duplicate ingests
        from being an error.
        """
        # Ingest the first time.
        self.task.run([self.good_file], run=self.outputRun)
        # Attempt to ingest a second time with skip_existing_exposures=False
        # (default).  This should fail.
        with self.assertRaises(RuntimeError):
            self.task.run([self.good_file], run=self.outputRun)
        # Try again with `skip_existing_exposures=True.
        self.task.run([self.good_file], run=self.outputRun, skip_existing_exposures=True)

        # Now skip ingest completely.
        self.task.run([self.good_file], run=self.outputRun, skip_ingest=True)

    def testUpdateExposureRecords(self):
        """Test that update_exposure_records=True allows metadata to be
        modified.
        """
        config = RawIngestTask.ConfigClass(failFast=True)
        task = RawIngestTask(config=config, butler=self.butler)
        with open(os.path.join(INGESTDIR, "sidecar_data", "dataset_1.json")) as file:
            metadata = json.load(file)
        # Modify unique identifiers to avoid clashes with ingests from
        # other test methods in this test case, because those share a a
        # data repository.
        metadata["observation_id"] = "DummyDataset_testUpdateExposureRecords"
        metadata["observation_counter"] = 10
        metadata["exposure_id"] = 500
        metadata["exposure_group"] = "50"
        metadata["visit_id"] = 500
        base_filename = "dataset"
        try:
            # Copy the original file to be ingested (.yaml) to a temporary
            # directory, and write the new metadata next to it.
            tmp_dir = tempfile.mkdtemp(dir=TESTDIR)
            raw_filename = os.path.join(tmp_dir, f"{base_filename}.yaml")
            sidecar_filename = os.path.join(tmp_dir, f"{base_filename}.json")
            shutil.copy(self.good_file, raw_filename)
            with open(sidecar_filename, "w") as sidecar_file:
                json.dump(metadata, sidecar_file)
            task.run([raw_filename], run=self.outputRun)
            (record1,) = set(
                self.butler.registry.queryDimensionRecords("exposure", instrument="DummyCam", exposure=500)
            )
            self.assertEqual(record1.exposure_time, metadata["exposure_time"])
            # Modify some metadata and repeat the process to update the
            # exposure.
            metadata["exposure_time"] *= 2.0
            metadata["exposure_time_requested"] *= 2.0
            with open(sidecar_filename, "w") as sidecar_file:
                json.dump(metadata, sidecar_file)
            task.run(
                [raw_filename], run=self.outputRun, skip_existing_exposures=True, update_exposure_records=True
            )
            (record2,) = set(
                self.butler.registry.queryDimensionRecords("exposure", instrument="DummyCam", exposure=500)
            )
            self.assertEqual(record2.exposure_time, record1.exposure_time * 2)
        finally:
            shutil.rmtree(tmp_dir, ignore_errors=True)


class TestRawIngestTaskPickle(unittest.TestCase):
    """Test that pickling of the RawIngestTask works properly."""

    @classmethod
    def setUpClass(cls):
        cls.root = tempfile.mkdtemp(dir=TESTDIR)
        cls.creatorButler = butlerTests.makeTestRepo(cls.root, {})

    @classmethod
    def tearDownClass(cls):
        if cls.root is not None:
            shutil.rmtree(cls.root, ignore_errors=True)

    def setUp(self):
        self.butler = butlerTests.makeTestCollection(self.creatorButler, uniqueId=self.id())

        self.config = RawIngestTask.ConfigClass()
        self.config.transfer = "copy"  # safe non-default value
        self.task = RawIngestTask(config=self.config, butler=self.butler)

    def testPickleTask(self):
        stream = pickle.dumps(self.task)
        copy = pickle.loads(stream)
        self.enterContext(copy.butler)
        self.assertEqual(self.task.getFullName(), copy.getFullName())
        self.assertEqual(self.task.log.name, copy.log.name)
        self.assertEqual(self.task.config, copy.config)
        self.assertEqual(self.task.butler._config, copy.butler._config)
        self.assertEqual(list(self.task.butler.collections.defaults), list(copy.butler.collections.defaults))
        self.assertEqual(self.task.butler.run, copy.butler.run)
        self.assertEqual(self.task.universe, copy.universe)
        self.assertEqual(self.task.datasetType, copy.datasetType)


if __name__ == "__main__":
    unittest.main()
