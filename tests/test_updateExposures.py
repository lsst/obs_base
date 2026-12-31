# This file is part of obs_base.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (http://www.lsst.org).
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

"""Unit tests for the script behind butler update-exposures-from-raws."""

import tempfile
import unittest
import unittest.mock

from lsst.daf.butler import Butler
from lsst.obs.base.instrument_tests import DummyCam
from lsst.obs.base.script.updateExposures import updateExposures


class UpdateExposuresTestCase(unittest.TestCase):
    """Test `updateExposures`."""

    def test_where(self) -> None:
        """Test that the instrument applies to the whole user expression."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as root:
            config = Butler.makeRepo(root)
            with Butler.from_config(config, writeable=True) as butler:
                DummyCam().register(butler.registry)
            with unittest.mock.patch("lsst.obs.base.script.updateExposures.QueryDatasets") as query:
                query.return_value.getDatasets.return_value = []
                updateExposures(root, "DummyCam", "exposure = 1 OR exposure = 2", ())
        self.assertEqual(
            query.call_args.kwargs["where"], "(exposure = 1 OR exposure = 2) AND instrument = 'DummyCam'"
        )


if __name__ == "__main__":
    unittest.main()
