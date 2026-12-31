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
from scipy.stats import qmc

import lsst.afw.detection as afwDet
import lsst.afw.image as afwImage
import lsst.geom
import lsst.utils.tests
from lsst.afw.geom import SpanSet
from lsst.meas.algorithms import SkyObjectsConfig
from lsst.meas.algorithms.skyObjects import generateSkyObjects


class SkyObjectsTestCase(lsst.utils.tests.TestCase):
    """Test the placement of sky objects."""

    def setUp(self):
        rng = np.random.Generator(np.random.MT19937(1))
        bbox = lsst.geom.Box2I(lsst.geom.Point2I(1000, -200), lsst.geom.Extent2I(400, 300))
        self.mask = afwImage.Mask(bbox)
        detected = self.mask.getPlaneBitMask("DETECTED")
        for x, y, radius in zip(rng.integers(0, 400, 60), rng.integers(0, 300, 60), rng.integers(1, 15, 60)):
            spans = SpanSet.fromShape(int(radius), offset=(int(x) + 1000, int(y) - 200))
            spans.clippedTo(self.mask.getBBox()).setMask(self.mask, detected)
        self.config = SkyObjectsConfig()
        self.config.nSources = 30

    def generateWithSpans(self, seed):
        """Place the objects with operations on sets of spans only.

        Parameters
        ----------
        seed : `int`
            Seed of the sequence of positions.

        Returns
        -------
        footprints : `list` [`lsst.afw.detection.Footprint`]
            The expected footprints.
        """
        radius = int(self.config.sourceRadius)
        box = self.mask.getBBox()
        box.grow(-(radius + 1))
        avoid = SpanSet.fromMask(self.mask, self.mask.getPlaneBitMask(self.config.avoidMask))
        if self.config.growMask > 0:
            avoid = avoid.dilated(self.config.growMask)
        nTrials = self.config.nTrialSources or self.config.nTrialSourcesMultiplier*self.config.nSources
        sample = qmc.scale(qmc.Halton(d=2, seed=seed).random(nTrials), list(box.getMin()), list(box.getMax()))
        footprints = []
        for x, y in sample.astype(int):
            spans = SpanSet.fromShape(radius, offset=(x, y))
            if len(footprints) < self.config.nSources and not spans.overlaps(avoid):
                footprint = afwDet.Footprint(spans, self.mask.getBBox())
                footprint.addPeak(x, y, 0)
                footprints.append(footprint)
                avoid = avoid.union(spans.dilated(radius))
        return footprints

    def testPlacement(self):
        """Test that objects avoid the mask and each other."""
        original = self.mask.array.copy()
        for growMask, radius, nSources in ((0, 8, 30), (3, 8, 30), (0, 3, 200), (0, 8, 5)):
            self.config.growMask = growMask
            self.config.sourceRadius = radius
            self.config.nSources = nSources
            for seed in (1, 42):
                with self.subTest(growMask=growMask, radius=radius, nSources=nSources, seed=seed):
                    footprints = generateSkyObjects(self.mask, seed, self.config)
                    expected = self.generateWithSpans(seed)
                    self.assertGreater(len(footprints), 0)
                    self.assertLessEqual(len(footprints), nSources)
                    self.assertEqual([footprint.spans for footprint in footprints],
                                     [footprint.spans for footprint in expected])
                    self.assertEqual([[peak.getI() for peak in footprint.peaks] for footprint in footprints],
                                     [[peak.getI() for peak in footprint.peaks] for footprint in expected])
                    self.assertTrue(all(footprint.getRegion() == self.mask.getBBox()
                                        for footprint in footprints))
        self.assertFloatsEqual(self.mask.array, original)

    def testFullMask(self):
        """Test that no objects are placed if there is no space."""
        self.mask.array[:] |= self.mask.getPlaneBitMask("DETECTED")
        self.assertEqual(generateSkyObjects(self.mask, 1, self.config), [])


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    """Test for leaks of memory and file descriptors."""


def setup_module(module):
    """Configure pytest."""
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
