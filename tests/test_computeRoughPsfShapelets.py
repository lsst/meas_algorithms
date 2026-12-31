# This file is part of meas_algorithms.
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
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

import unittest

import numpy as np

import lsst.afw.detection as afwDet
import lsst.afw.image as afwImage
import lsst.afw.table as afwTable
import lsst.geom
import lsst.utils.tests
from lsst.meas.algorithms.computeRoughPsfShapelets import ComputeRoughPsfShapeletsTask
from lsst.shapelet import LAGUERRE, ShapeletFunction, computeSize


class ComputeRoughPsfShapeletsTestCase(lsst.utils.tests.TestCase):
    """Test ComputeRoughPsfShapeletsTask on stars with the shape of a ring."""

    def setUp(self):
        rng = np.random.default_rng(1)
        y, x = np.mgrid[-20:21, -20:21]
        # The difference of two Gaussians is not a Gaussian but has no
        # dependence on the angle.
        rr = x**2 + y**2
        stamp = np.exp(-0.5*rr/3.5**2) - 0.7*np.exp(-0.5*rr/2.0**2)
        stamp /= stamp.sum()
        self.maskedImage = afwImage.MaskedImageF(440, 440)
        image = self.maskedImage.image.array
        for j in range(4):
            for i in range(4):
                image[30 + 100*j:71 + 100*j, 30 + 100*i:71 + 100*i] += 2e5*rng.uniform(0.5, 1.5)*stamp
        self.maskedImage.variance.array[:] = 100 + image
        image += rng.normal(0, np.sqrt(self.maskedImage.variance.array))

    def testRadial(self):
        """Test that ``radial`` holds the terms without dependence on angle."""
        schema = afwTable.SourceTable.makeMinimalSchema()
        task = ComputeRoughPsfShapeletsTask(schema=schema)
        footprints = afwDet.FootprintSet(self.maskedImage, afwDet.Threshold(30.0), "DETECTED", 30)
        catalog = afwTable.SourceCatalog(afwTable.SourceTable.make(schema, afwTable.IdFactory.makeSimple()))
        footprints.makeSources(catalog)
        result = task.run(masked_image=self.maskedImage, catalog=catalog, seed=1)

        order = task.config.shapelet_order
        circle = [lsst.geom.Point2D(1.3*np.cos(t), 1.3*np.sin(t)) for t in np.linspace(0, 2*np.pi, 25)]
        radial = []
        for index in range(computeSize(order)):
            coefficients = np.zeros(computeSize(order))
            coefficients[index] = 1.0
            evaluator = ShapeletFunction(order, LAGUERRE, coefficients).evaluate()
            if np.ptp([evaluator(point) for point in circle]) < 1e-10:
                radial.append(index)
        self.assertEqual(len(radial), order//2 + 1)
        self.assertFloatsEqual(np.array(result.radial), result.shapelet.getCoefficients()[radial])


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    """Test for leaks of memory and file descriptors."""


def setup_module(module):
    """Configure pytest."""
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
