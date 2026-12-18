
__all__ = [
    "DynamicDetectionConfig",
    "DynamicDetectionTask",
    "InsufficientSourcesError",
    "ZeroFootprintError",
]

import numpy as np

from lsst.pex.config import Field, ConfigurableField, FieldValidationError

from .detection import SourceDetectionConfig, SourceDetectionTask
from .skyObjects import SkyObjectsTask
from .subtractBackground import TooManyMaskedPixelsError, SubtractBackgroundConfig, SubtractBackgroundTask

from lsst.afw.detection import FootprintSet
from lsst.afw.geom import makeCdMatrix, makeSkyWcs, SpanSet
from lsst.afw.table import SourceCatalog, SourceTable
from lsst.meas.base import ForcedMeasurementTask
from lsst.pipe.base import AlgorithmError, Struct

import lsst.afw.image
import lsst.afw.math
import lsst.geom as geom


class InsufficientSourcesError(AlgorithmError):
    """Raised if an insufficient number of sky sources are found for
    dynamic detection.

    Parameters
    ----------
    msg : `str`
        Error message.
    nGoodPix : `int`
        Number of good pixels (i.e. not NO_DATA or BAD).
    nPix : `int`
        Total number of pixels.
    **kwargs : `dict`, optional
        Additional keyword arguments to initialize the Exception base class.
    """
    def __init__(self, msg, nGoodPix, nPix, **kwargs):
        self.msg = msg
        self._metadata = kwargs
        super().__init__(msg, **kwargs)
        self._metadata["nGoodPix"] = int(nGoodPix)
        self._metadata["nPix"] = int(nPix)

    def __str__(self):
        # Exception doesn't handle **kwargs, so we need a custom str.
        return f"{self.msg}: {self.metadata}"

    @property
    def metadata(self):
        for key, value in self._metadata.items():
            if not isinstance(value, (int, float, str)):
                raise TypeError(f"{key} is of type {type(value)}, but only (int, float, str) are allowed.")
        return self._metadata


class ZeroFootprintError(AlgorithmError):
    """Raised if no footprints are detected in the image.

    Parameters
    ----------
    msg : `str`
        Error message.
    **kwargs : `dict`, optional
        Additional keyword arguments to initialize the Exception base class.
    """
    def __init__(self, msg, **kwargs):
        self.msg = msg
        self._metadata = kwargs
        super().__init__(msg, **kwargs)

    def __str__(self):
        # Exception doesn't handle **kwargs, so we need a custom str.
        return f"{self.msg}: {self.metadata}"

    @property
    def metadata(self):
        for key, value in self._metadata.items():
            if not isinstance(value, (int, float, str)):
                raise TypeError(f"{key} is of type {type(value)}, but only (int, float, str) are allowed.")
        return self._metadata


class DynamicDetectionConfig(SourceDetectionConfig):
    """Configuration for DynamicDetectionTask
    """
    prelimThresholdFactor = Field(dtype=float, default=0.5,
                                  doc="Factor by which to multiply the main detection threshold "
                                  "(thresholdValue) to use for first pass (to find sky objects).")
    prelimNegMultiplier = Field(dtype=float, default=2.5,
                                doc="Multiplier for the negative (relative to positive) polarity "
                                "detections threshold to use for first pass (to find sky objects).")
    skyObjects = ConfigurableField(target=SkyObjectsTask, doc="Generate sky objects.")
    minGoodPixelFraction = Field(dtype=float, default=0.005,
                                 doc="Minimum fraction of 'good' pixels required to be deemed "
                                 "worthwhile for an attempt at further processing.")
    doThresholdScaling = Field(dtype=bool, default=False,  # True,
                               doc="Scale the threshold level to get empirically measured S/N requested?")
    minThresholdScaleFactor = Field(dtype=float, default=0.1, optional=True,
                                    doc="Mininum threshold scaling allowed (i.e. it will be set to this "
                                    "if the computed value is smaller than it). Set to None for no limit.")
    maxThresholdScaleFactor = Field(dtype=float, default=10.0, optional=True,
                                    doc="Maximum threshold scaling allowed (i.e. it will be set to this "
                                    "if the computed value is greater than it). Set to None for no limit.")
    doBackgroundTweak = Field(dtype=bool, default=True,
                              doc="Tweak background level so median PSF flux of sky objects is zero?")
    minBackgroundTweak = Field(dtype=float, default=-100.0, optional=True,
                               doc="Mininum background tweak allowed (i.e. it will be set to this "
                               "if the computed value is smaller than it). Set to None for no limit.")
    maxBackgroundTweak = Field(dtype=float, default=100.0, optional=True,
                               doc="Maximum background tweak allowed (i.e. it will be set to this "
                               "if the computed value is greater than it). Set to None for no limit.")
    minFractionSources = Field(dtype=float, default=0.02,
                               doc="Minimum fraction of the requested number of sky sources for dynamic "
                               "detection to be considered a success. If the number of good sky sources "
                               "identified falls below this threshold, an InsufficientSourcesError error "
                               "is raised so that this dataId is no longer considered in downstream "
                               "processing.")
    doBrightPrelimDetection = Field(dtype=bool, default=True,
                                    doc="Do initial bright detection pass where footprints are grown "
                                    "by brightGrowFactor?")
    brightDetectionIterMax = Field(dtype=int, default=10,
                                   doc="Maximum number of iterations in the initial bright detection "
                                   "pass.")
    brightMultiplier = Field(dtype=float, default=2000.0,
                             doc="Multiplier to apply to the prelimThresholdFactor for the "
                             "\"bright\" detections stage (want this to be large to only "
                             "detect the brightest sources).")
    brightNegFactor = Field(dtype=float, default=2.2,
                            doc="Factor by which to multiply the threshold for the negative polatiry "
                            "detections for the \"bright\" detections stage (this needs to be fairly "
                            "low given the nature of the negative polarity detections in the very "
                            "large positive polarity threshold).")
    brightGrowFactor = Field(dtype=int, default=40,
                             doc="Factor by which to grow the footprints of sources detected in the "
                             "\"bright\" detections stage (want this to be large to mask wings of "
                             "bright sources).")
    brightMaskFractionMax = Field(dtype=float, default=0.95,
                                  doc="Maximum allowed fraction of masked pixes from the \"bright\" "
                                  "detection stage (to mask regions unsuitable for sky sourcess). "
                                  "If this fraction is exeeded, the detection threshold for this stage "
                                  "will be increased by bisectFactor until the fraction of masked "
                                  "pixels drops below this threshold.")
    bisectFactor = Field(dtype=float, default=1.2,
                         doc="Factor by which to increase thresholds in brightMaskFractionMax loop.")
    allowMaskErode = Field(dtype=bool, default=True,
                           doc="Crowded/large fill-factor fields make it difficult to find "
                           "suitable locations to lay down sky objects. To allow for best effort "
                           "sky source placement, if True, this allows for a slight erosion of "
                           "the detection masks.")
    maxPeakToFootRatio = Field(dtype=float, default=150.0,
                               doc="Maximum ratio of peak per footprint in the detection mask. "
                               "This is to help prevent single contiguous footprints that nothing "
                               "can be done with (i.e. deblending will be skipped). If the current "
                               "detection plane does not satisfy this constraint, the detection "
                               "threshold is increased iteratively until it is. This behaviour is "
                               "intended to be an effective no-op for most \"typical\" scenes/standard "
                               "quality observations, but can avoid total meltdown in, e.g. very "
                               "crowded regions.",
                               deprecated="Superceded by maxPeaksMax. Will be removed after v31.")
    maxPeaksMax = Field(dtype=int, default=800,
                        doc="Maximum number of peaks in any footprint. This is to help prevent "
                        "large single contiguous footprints that nothing can be done with (i.e. "
                        "deblending will be skipped). If the current detection plane does not "
                        "satisfy this constraint, the detection threshold is increased iteratively "
                        "until it does. This behaviour is intended to be an effective no-op for "
                        "most \"typical\" scenes/standard quality observations, but can avoid total "
                        "meltdown in, e.g. very crowded regions.  One should consider the value "
                        "set for config.multibandDeblend.maxNumberOfPeaks when setting the value "
                        "here.")

    def setDefaults(self):
        SourceDetectionConfig.setDefaults(self)
        self.skyObjects.nSources = 1000  # For good statistics
        for maskStr in ["SAT"]:
            if maskStr not in self.skyObjects.avoidMask:
                self.skyObjects.avoidMask.append(maskStr)
            if maskStr not in self.background.ignoredPixelMask:
                self.background.ignoredPixelMask.append(maskStr)
        self.maskPlanesToIgnoreInTempWide = ["DETECTED_NEGATIVE"]

    def validate(self):
        super().validate()

        if self.doApplyFlatBackgroundRatio:
            raise ValueError("DynamicDetectionTask does not support doApplyFlatBackgroundRatio.")

        if self.doThresholdScaling:
            if self.minThresholdScaleFactor and self.maxThresholdScaleFactor:
                if self.minThresholdScaleFactor > self.maxThresholdScaleFactor:
                    msg = "minThresholdScaleFactor must be <= maxThresholdScaleFactor"
                    raise FieldValidationError(
                        DynamicDetectionConfig.doThresholdScaling, self, msg,
                    )

        if self.doBackgroundTweak:
            if self.minBackgroundTweak and self.maxBackgroundTweak:
                if self.minBackgroundTweak > self.maxBackgroundTweak:
                    msg = "minBackgroundTweak must be <= maxBackgroundTweak"
                    raise FieldValidationError(
                        DynamicDetectionConfig.doBackgroundTweak, self, msg,
                    )


class DynamicDetectionTask(SourceDetectionTask):
    """Detection of sources on an image with a dynamic threshold

    We first detect sources using a lower threshold than normal (see config
    parameter ``prelimThresholdFactor``) in order to identify good sky regions
    (configurable ``skyObjects``). Then we perform forced PSF photometry on
    those sky regions. Using those PSF flux measurements and estimated errors,
    we set the threshold so that the stdev of the measurements matches the
    median estimated error.

    Besides the usual initialisation of configurables, we also set up
    the forced measurement which is deliberately not represented in
    this Task's configuration parameters because we're using it as
    part of the algorithm and we don't want to allow it to be modified.
    """
    ConfigClass = DynamicDetectionConfig
    _DefaultName = "dynamicDetection"

    def __init__(self, *args, **kwargs):

        SourceDetectionTask.__init__(self, *args, **kwargs)
        self.makeSubtask("skyObjects")

        # Set up forced measurement.
        config = ForcedMeasurementTask.ConfigClass()
        config.plugins.names = ["base_TransformedCentroid", "base_PsfFlux"]
        # We'll need the "centroid" and "psfFlux" slots
        for slot in ("shape", "psfShape", "apFlux", "modelFlux", "gaussianFlux", "calibFlux"):
            setattr(config.slots, slot, None)
        config.copyColumns = {}
        self.skySchema = SourceTable.makeMinimalSchema()
        self.skyMeasurement = ForcedMeasurementTask(config=config, name="skyMeasurement", parentTask=self,
                                                    refSchema=self.skySchema)

    def calculateThreshold(self, exposure, seed, sigma=None, minFractionSourcesFactor=1.0,
                           isBgTweak=False, nPixMaskErode=None, maxMaskErodeIter=10):
        """Calculate new threshold

        This is the main functional addition to the vanilla
        `SourceDetectionTask`.

        We identify sky objects and perform forced PSF photometry on
        them. Using those PSF flux measurements and estimated errors,
        we set the threshold so that the stdev of the measurements
        matches the median estimated error.

        Parameters
        ----------
        exposure : `lsst.afw.image.Exposure`
            Exposure on which we're detecting sources.
        seed : `int`
            RNG seed to use for finding sky objects.
        sigma : `float`, optional
            Gaussian sigma of smoothing kernel; if not provided,
            will be deduced from the exposure's PSF.
        minFractionSourcesFactor : `float`
            Change the fraction of required sky sources from that set in
            ``self.config.minFractionSources`` by this factor.  NOTE: this
            is intended for use in the background tweak pass (the detection
            threshold is much lower there, so many more pixels end up marked
            as DETECTED or DETECTED_NEGATIVE, leaving less room for sky
            object placement).
        isBgTweak : `bool`
           Set to ``True`` for the background tweak pass (for more helpful
           log messages).
        nPixMaskErode : `int`, optional
            Number of pixels by which to erode the detection masks on each
            iteration of best-effort sky object placement.
        maxMaskErodeIter : `int`, optional
            Maximum number of iterations for the detection mask erosion.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            Result struct with components:

            ``multiplicative``
                Multiplicative factor to be applied to the
                configured detection threshold (`float`).
            ``additive``
                Additive factor to be applied to the background
                level (`float`).

        Raises
        ------
        InsufficientSourcesError
            Raised if the number of good sky sources found is less than the
            minimum fraction
            (``self.config.minFractionSources``*``minFractionSourcesFactor``)
            of the number requested (``self.skyObjects.config.nSources``).
        """
        wcsIsNone = exposure.getWcs() is None
        if wcsIsNone:  # create a dummy WCS as needed by ForcedMeasurementTask
            self.log.info("WCS for exposure is None.  Setting a dummy WCS for dynamic detection.")
            exposure.setWcs(makeSkyWcs(crpix=geom.Point2D(0, 0),
                                       crval=geom.SpherePoint(0, 0, geom.degrees),
                                       cdMatrix=makeCdMatrix(scale=1e-5*geom.degrees)))
        minNumSources = int(self.config.minFractionSources*self.skyObjects.config.nSources)
        # Reduce the number of sky sources required if requested, but ensure
        # a minumum of 3.
        if minFractionSourcesFactor != 1.0:
            minNumSources = max(3, int(minNumSources*minFractionSourcesFactor))
        fp = self.skyObjects.run(exposure.maskedImage.mask, seed)

        if self.config.allowMaskErode:
            detectedMaskPlanes = ["DETECTED", "DETECTED_NEGATIVE"]
            mask = exposure.maskedImage.mask
            for nIter in range(maxMaskErodeIter):
                if nIter > 0:
                    fp = self.skyObjects.run(mask, seed)
                if len(fp) < int(2*minNumSources):  # Allow for measurement failures
                    self.log.info("Current number of sky sources is below 2*minimum required "
                                  "(%d < %d, allowing for some subsequent measurement failures). "
                                  "Allowing erosion of detected mask planes for sky placement "
                                  "nIter: %d [of %d max]",
                                  len(fp), 2*minNumSources, nIter, maxMaskErodeIter)
                    if nPixMaskErode is None:
                        if len(fp) == 0:
                            nPixMaskErode = 4
                        elif len(fp) < int(0.75*minNumSources):
                            nPixMaskErode = 2
                        else:
                            nPixMaskErode = 1
                    for maskName in detectedMaskPlanes:
                        # Compute the eroded detection mask plane using SpanSet
                        detectedMaskBit = mask.getPlaneBitMask(maskName)
                        detectedMaskSpanSet = SpanSet.fromMask(mask, detectedMaskBit)
                        detectedMaskSpanSet = detectedMaskSpanSet.eroded(nPixMaskErode)
                        # Clear the detected mask plane
                        detectedMask = mask.getMaskPlane(maskName)
                        mask.clearMaskPlane(detectedMask)
                        # Set the mask plane to the eroded one
                        detectedMaskSpanSet.setMask(mask, detectedMaskBit)
                else:
                    break

        skyFootprints = FootprintSet(exposure.getBBox())
        skyFootprints.setFootprints(fp)
        table = SourceTable.make(self.skyMeasurement.schema)
        catalog = SourceCatalog(table)
        catalog.reserve(len(skyFootprints.getFootprints()))
        skyFootprints.makeSources(catalog)
        key = catalog.getCentroidSlot().getMeasKey()
        for source in catalog:
            peaks = source.getFootprint().getPeaks()
            assert len(peaks) == 1
            source.set(key, peaks[0].getF())
            # Coordinate covariance is not used, so don't bother calulating it.
            source.updateCoord(exposure.getWcs(), include_covariance=False)

        # Forced photometry on sky objects
        self.skyMeasurement.run(catalog, exposure, catalog, exposure.getWcs())

        # Calculate new threshold
        fluxes = catalog["base_PsfFlux_instFlux"]
        area = catalog["base_PsfFlux_area"]
        good = (~catalog["base_PsfFlux_flag"] & np.isfinite(fluxes))

        if good.sum() < minNumSources:
            if not isBgTweak:
                msg = (f"Insufficient good sky source flux measurements ({good.sum()} < "
                       f"{minNumSources}) for dynamic threshold calculation.")
            else:
                msg = (f"Insufficient good sky source flux measurements ({good.sum()} < "
                       f"{minNumSources}) for background tweak calculation.")

            nPix = exposure.mask.array.size
            badPixelMask = lsst.afw.image.Mask.getPlaneBitMask(["NO_DATA", "BAD"])
            nGoodPix = np.sum(exposure.mask.array & badPixelMask == 0)
            if nGoodPix/nPix > 0.2:
                detectedPosPixelMask = lsst.afw.image.Mask.getPlaneBitMask(["DETECTED"])
                detectedNegPixelMask = lsst.afw.image.Mask.getPlaneBitMask(["DETECTED_NEGATIVE"])
                nDetectedPix = np.sum(((exposure.mask.array & detectedPosPixelMask != 0)
                                      | (exposure.mask.array & detectedNegPixelMask != 0))
                                      & (exposure.mask.array & badPixelMask == 0))
                msg += (" However, {} of {} ({:.3f}%) pixels are not marked NO_DATA or BAD, "
                        "so there should be sufficient area to locate suitable sky sources. "
                        "Note that {} of {} ({:.3f}%) \"good\" pixels were marked "
                        "as DETECTED or DETECTED_NEGATIVE.".format(
                            nGoodPix, nPix, 100.0*nGoodPix/nPix,
                            nDetectedPix, nGoodPix, 100.0*nDetectedPix/nGoodPix))
                raise InsufficientSourcesError(msg, nGoodPix, nPix)
            raise InsufficientSourcesError(msg, nGoodPix, nPix)

        if not isBgTweak:
            self.log.info("Number of good sky sources used for dynamic detection: %d (of %d requested).",
                          good.sum(), self.skyObjects.config.nSources)
        else:
            self.log.info("Number of good sky sources used for dynamic detection background tweak:"
                          " %d (of %d requested).", good.sum(), self.skyObjects.config.nSources)

        bgMedian = np.median((fluxes/area)[good])
        lq, uq = np.percentile(fluxes[good], [25.0, 75.0])
        stdevMeas = 0.741*(uq - lq)
        medianError = np.median(catalog["base_PsfFlux_instFluxErr"][good])
        if wcsIsNone:
            exposure.setWcs(None)
        return Struct(multiplicative=stdevMeas/medianError, additive=bgMedian)

    def detectFootprints(self, exposure, doSmooth=True, sigma=None, clearMask=True, expId=None,
                         background=None, backgroundToPhotometricRatio=None):
        """Detect footprints with a dynamic threshold

        This varies from the vanilla ``detectFootprints`` method because we
        do detection three times: first with a high threshold to detect
        "bright" (both positive and negative, the latter to identify very
        over-subtracted regions) sources for which we grow the DETECTED and
        DETECTED_NEGATIVE masks significantly to account for wings.  Second,
        with a low threshold to mask all non-empty regions of the image. These
        two masks are combined and used to identify regions of sky
        uncontaminated by objects.  A final round of detection is then done
        with the new calculated threshold.

        Parameters
        ----------
        exposure : `lsst.afw.image.Exposure`
            Exposure to process; DETECTED{,_NEGATIVE} mask plane will be
            set in-place.
        doSmooth : `bool`, optional
            If True, smooth the image before detection using a Gaussian
            of width ``sigma``.
        sigma : `float`, optional
            Gaussian Sigma of PSF (pixels); used for smoothing and to grow
            detections; if `None` then measure the sigma of the PSF of the
            ``exposure``.
        clearMask : `bool`, optional
            Clear both DETECTED and DETECTED_NEGATIVE planes before running
            detection.
        expId : `int`, optional
            Exposure identifier, used as a seed for the random number
            generator. If absent, the seed will be the sum of the image.
        background : `lsst.afw.math.BackgroundList`, optional
            Background that was already subtracted from the exposure; will be
            modified in-place if ``reEstimateBackground=True``.
        backgroundToPhotometricRatio : `lsst.afw.image.Image`, optional
            Unused; if set will Raise.

        Returns
        -------
        results : `lsst.pipe.base.Struct`
            The results `~lsst.pipe.base.Struct` contains:

            ``positive``
                Positive polarity footprints.
                (`lsst.afw.detection.FootprintSet` or `None`)
            ``negative``
                Negative polarity footprints.
                (`lsst.afw.detection.FootprintSet` or `None`)
            ``numPos``
                Number of footprints in positive or 0 if detection polarity was
                negative. (`int`)
            ``numNeg``
                Number of footprints in negative or 0 if detection polarity was
                positive. (`int`)
            ``background``
                Re-estimated background.  `None` or the input ``background``
                if ``reEstimateBackground==False``.
                (`lsst.afw.math.BackgroundList`)
            ``factor``
                Multiplication factor applied to the configured detection
                threshold. (`float`)
            ``prelim``
                Results from preliminary detection pass.
                (`lsst.pipe.base.Struct`)
        """
        adaptBackgroundBinSize = 0
        if backgroundToPhotometricRatio is not None:
            raise RuntimeError("DynamicDetectionTask does not support backgroundToPhotometricRatio.")
        maskedImage = exposure.maskedImage

        if clearMask:
            self.clearMask(maskedImage.mask)
        else:
            oldDetected = maskedImage.mask.array & maskedImage.mask.getPlaneBitMask(["DETECTED",
                                                                                     "DETECTED_NEGATIVE"])
        nPix = maskedImage.mask.array.size
        badPixelMask = lsst.afw.image.Mask.getPlaneBitMask(["NO_DATA", "BAD"])
        nGoodPix = np.sum(maskedImage.mask.array & badPixelMask == 0)
        self.log.info("Number of good data pixels (i.e. not NO_DATA or BAD): {} ({:.2f}% of total)".
                      format(nGoodPix, 100*nGoodPix/nPix))
        if nGoodPix/nPix < self.config.minGoodPixelFraction:
            msg = (f"Image has a very low good pixel fraction ({nGoodPix} of {nPix}), so not worth further "
                   "consideration")
            raise TooManyMaskedPixelsError(msg)

        with self.tempWideBackgroundContext(exposure):
            # Could potentially smooth with a wider kernel than the PSF in
            # order to better pick up the wings of stars and galaxies, but for
            # now sticking with the PSF as that's more simple.
            psf = self.getPsf(exposure, sigma=sigma)
            convolveResults = self.convolveImage(maskedImage, psf, doSmooth=doSmooth)
            if self.config.doThresholdScaling:
                if self.config.doBrightPrelimDetection:
                    brightDetectedMask, brightFactorNeg = self._computeBrightDetectionMask(
                        maskedImage, convolveResults)
                    # Scale the factor for negative polarity detections based
                    # on what was required in the bright detection pass to
                    # avoid too many pixels marked as DETECTED_NEGATIVE (but
                    # capping it at 20.0 as a guardrail).
                    factorNeg = min(20.0, brightFactorNeg/self.config.brightNegFactor)
            else:
                prelim = None
                factor = 1.0
                factorNeg = 1.0

            # seed needs to fit in a C++ 'int' so pybind doesn't choke on it
            seed = (expId if expId is not None else int(maskedImage.image.array.sum())) % (2**31 - 1)

            middle = convolveResults.middle
            sigma = convolveResults.sigma
            if self.config.doThresholdScaling:
                factorNeg *= self.config.prelimNegMultiplier*self.config.prelimThresholdFactor
                prelim = self.applyThreshold(
                    middle, maskedImage.getBBox(), factor=self.config.prelimThresholdFactor,
                    factorNeg=factorNeg
                )
                self.finalizeFootprints(
                    maskedImage.mask, prelim, sigma, factor=self.config.prelimThresholdFactor,
                    factorNeg=factorNeg
                )
                if self.config.doBrightPrelimDetection:
                    # Combine prelim and bright detection masks for multiplier
                    # determination.
                    maskedImage.mask.array |= brightDetectedMask

                # Calculate the proper threshold
                threshResults = self.calculateThreshold(exposure, seed, sigma=sigma)
                if (self.config.minThresholdScaleFactor
                        and threshResults.multiplicative < self.config.minThresholdScaleFactor):
                    self.log.warning("Measured threshold scaling factor (%.2f) is outside [min, max] "
                                     "bounds [%.2f, %.2f].  Setting factor to lower limit: %.2f.",
                                     threshResults.multiplicative, self.config.minThresholdScaleFactor,
                                     self.config.maxThresholdScaleFactor, self.config.minThresholdScaleFactor)
                    factor = self.config.minThresholdScaleFactor
                elif (self.config.maxThresholdScaleFactor
                        and threshResults.multiplicative > self.config.maxThresholdScaleFactor):
                    self.log.warning("Measured threshold scaling factor (%.2f) is outside [min, max] "
                                     "bounds [%.2f, %.2f].  Setting factor to upper limit: %.2f.",
                                     threshResults.multiplicative, self.config.minThresholdScaleFactor,
                                     self.config.maxThresholdScaleFactor, self.config.maxThresholdScaleFactor)
                    factor = self.config.maxThresholdScaleFactor
                else:
                    factor = threshResults.multiplicative
                # Also scale the factor for negative polarity detections
                factorNeg *= factor
                self.log.info("Modifying configured detection threshold by factor %.2f to %.2f",
                              factor, factor*self.config.thresholdValue)

            growOverride = None
            inFinalize = True
            maxPeaksMax = self.config.maxPeaksMax
            minPeaksMax = int(0.16*maxPeaksMax)
            nIterFinalize = -1
            middleOrig = middle.clone()
            while inFinalize:
                inFinalize = False
                nIterFinalize += 1
                if nIterFinalize > 0:
                    middle = middleOrig.clone()
                # Blow away preliminary (low threshold) detection mask
                self.clearMask(maskedImage.mask)
                if not clearMask:
                    maskedImage.mask.array |= oldDetected

                # Rinse and repeat thresholding with new calculated threshold
                results = self.applyThreshold(
                    middle, maskedImage.getBBox(), factor=factor, factorNeg=factorNeg
                )
                results.prelim = prelim
                results.background = background if background is not None else lsst.afw.math.BackgroundList()
                if self.config.doTempLocalBackground:
                    self.applyTempLocalBackground(exposure, middle, results)
                self.finalizeFootprints(maskedImage.mask, results, sigma, factor=factor, factorNeg=factorNeg,
                                        growOverride=growOverride)
                if results.numPos == 0:
                    msg = "No footprints were detected, so further processing would be moot"
                    raise ZeroFootprintError(msg)
                else:
                    nPeaksMax = 0
                    nPeaksTot = 0
                    areaPerFootprintList = []
                    for fp in results.positive.getFootprints():
                        areaPerFootprintList.append(fp.getArea())
                    baseBinSize = self.config.background.binSize
                    deltaBinSize = min(int(baseBinSize/2), int(min(exposure.getBBox().getDimensions())/8))
                    self.log.warning("baseBinSize = %d; deltaBinSize = %d", baseBinSize, deltaBinSize)
                    nLarge4 = np.sum(
                        # [area > 8.0*baseBinSize**2 for area in areaPerFootprintList]
                        [area > 8.0*baseBinSize**2 for area in areaPerFootprintList]
                    )
                    nLarge3 = np.sum(
                        # [area > 8.0*baseBinSize**2 for area in areaPerFootprintList]
                        [area > 2.0*baseBinSize**2 for area in areaPerFootprintList]
                    )
                    nLarge2 = np.sum(
                        # [area > 2.0*baseBinSize**2 for area in areaPerFootprintList]
                        [area > baseBinSize**2 for area in areaPerFootprintList]
                    )
                    nLarge1 = np.sum(
                        # [area > baseBinSize**2 for area in areaPerFootprintList]
                        [area > baseBinSize**2/2.0 for area in areaPerFootprintList]
                    )
                    nLarge0 = np.sum(
                       # [area > baseBinSize**2/5 for area in areaPerFootprintList]
                       [area > baseBinSize**2/5.0 for area in areaPerFootprintList]
                    )
                    self.log.warning("Number of footprints with area > %.1f: %d",
                                     8.0*baseBinSize**2, nLarge4)
                    self.log.warning("Number of footprints with area > %.1f: %d",
                                     2.0*baseBinSize**2, nLarge3)
                    self.log.warning("Number of footprints with area > %.1f: %d",
                                     baseBinSize**2, nLarge2)
                    self.log.warning("Number of footprints with area > %.1f: %d",
                                     baseBinSize**2/2.0, nLarge1)
                    self.log.warning("Number of footprints with area > %.1f: %d",
                                     baseBinSize**2/5.0, nLarge0)

                    if 1:
                        if nLarge0 > 300 or nLarge1 > 80 or nLarge2 > 20 or nLarge3 > 0:
                            adaptBackgroundBinSize = max(adaptBackgroundBinSize,
                                                         baseBinSize + 1*deltaBinSize)
                        if nLarge3 > 1 or nLarge2 > 10 or nLarge1 > 200:
                            adaptBackgroundBinSize = max(adaptBackgroundBinSize,
                                                         baseBinSize + 2*deltaBinSize)
                            # adaptBackgroundBinSize = max(384, adaptBackgroundBinSize)
                        if nLarge3 > 4 or nLarge2 > 20 or nLarge1 > 300:
                            adaptBackgroundBinSize = max(adaptBackgroundBinSize,
                                                         baseBinSize + 3*deltaBinSize)
                            # adaptBackgroundBinSize = max(512, adaptBackgroundBinSize)
                        if nLarge3 > 5 or nLarge2 > 15 or nLarge1 > 60 or nLarge0 > 600:
                            adaptBackgroundBinSize = max(adaptBackgroundBinSize,
                                                         baseBinSize + 4*deltaBinSize)
                            # adaptBackgroundBinSize = max(640, adaptBackgroundBinSize)
                        if nLarge4 > 0:
                            adaptBackgroundBinSize = max(adaptBackgroundBinSize,
                                                         baseBinSize + 6*deltaBinSize)
                            maxPeaksMax = int(1.3*maxPeaksMax)
                            self.log.warning(
                                "Considering this an extreme case. Adjusting maxPeaksMax "
                                "[to %d].", maxPeaksMax)
                    if adaptBackgroundBinSize > 0:
                        self.log.warning("Lots of large area footprints. Adjusting background "
                                         "reestimation binSize from %d to %d.",
                                         self.config.background.binSize, adaptBackgroundBinSize)
                    if nIterFinalize == 0:
                        maxFractionalArea = 0.2
                    for fp in results.positive.getFootprints():
                        peaks = fp.peaks
                        nPeaksTot += len(peaks)
                        nPeaksMax = max(len(peaks), nPeaksMax)
                        fractionOfTotalArea = fp.getArea()/exposure.getBBox().getArea()
                        if nIterFinalize == 0:
                            if 0.5*nPeaksMax > maxPeaksMax:
                                if fractionOfTotalArea >= 0.6:
                                    adaptBackgroundBinSize = max(adaptBackgroundBinSize,
                                                                 baseBinSize + 18*deltaBinSize)
                                    maxPeaksMax = max(maxPeaksMax, 0.65*nPeaksMax)
                                if fractionOfTotalArea < 0.6 and fractionOfTotalArea >= 0.4:
                                    adaptBackgroundBinSize = max(adaptBackgroundBinSize,
                                                                 baseBinSize + 14*deltaBinSize)
                                if fractionOfTotalArea < 0.4 and fractionOfTotalArea >= 0.3:
                                    adaptBackgroundBinSize = max(adaptBackgroundBinSize,
                                                                 baseBinSize + 8*deltaBinSize)
                                    # adaptBackgroundBinSize = 500
                                    maxPeaksMax = max(maxPeaksMax, 0.45*nPeaksMax)
                                if fractionOfTotalArea < 0.3:
                                    adaptBackgroundBinSize = max(adaptBackgroundBinSize,
                                                                 baseBinSize + 4*deltaBinSize)
                                    # adaptBackgroundBinSize = 300
                                    maxPeaksMax = max(maxPeaksMax, 0.2*nPeaksMax)
                                self.log.warning(
                                    "Considering this an extreme case %s; "
                                    "area = %.1f  [fraction of total area = %.3f]. "
                                    "Adjusting maxPeaksMax [from %d to %d] and "
                                    "adaptBackgroundBinSize [from %d to %d].",
                                    fp, fp.getArea(), fp.getArea()/exposure.getBBox().getArea(),
                                    self.config.maxPeaksMax, maxPeaksMax,
                                    self.config.background.binSize, adaptBackgroundBinSize)
                    if nIterFinalize > 0 and nIterFinalize < 5 and nPeaksMax < minPeaksMax:
                        # The factor increase overshot, decrease it a tad
                        inFinalize = True
                        factor /= 1.02
                        self.log.warning("positive: nPeaksMax = %d [must be (%d, %d)]. "
                                         "Decreasing threshold factor to %.2f and re-running,",
                                         nPeaksMax, minPeaksMax, maxPeaksMax, factor)
                    else:
                        self.log.warning("positive: nPeaksMax = %d; nPeaksTot = %d", nPeaksMax, nPeaksTot)

                    if nPeaksMax > maxPeaksMax:
                        if nPeaksMax > 3*maxPeaksMax:
                            factor *= 1.4
                            factorNeg *= 1.4
                        elif nPeaksMax > 1.5*maxPeaksMax:
                            factor *= 1.3
                            factorNeg *= 1.3
                        else:
                            factor *= 1.15
                            factorNeg *= 1.15
                        if factor > 2.0:
                            if growOverride is None:
                                growOverride = 0.75*self.config.nSigmaToGrow
                            else:
                                growOverride *= 0.75
                            self.log.warning("Decreasing nSigmaToGrow to %.2f", growOverride)
                        if factor >= 6:
                            self.log.warning("New theshold value would be > 6 times the initially requested "
                                             "one (%.2f > %.2f). Leaving inFinalize iteration without "
                                             "getting the number of peaks per footprint below %.1f",
                                             factor*self.config.thresholdValue, self.config.thresholdValue,
                                             self.config.maxPeakToFootRatio)
                            inFinalize = False
                        else:
                            inFinalize = True
                            self.log.warning("positive: nPeaksMax = %d [must be (%d, %d)]. "
                                             "Increasing threshold factor to %.2f and re-running,",
                                             nPeaksMax, minPeaksMax, maxPeaksMax, factor)

            self.clearUnwantedResults(maskedImage.mask, results)

        maskBit = exposure.mask.getPlaneBitMask("DETECTED")
        nPixMasked = np.sum(np.bitwise_and(exposure.mask.array, maskBit))/maskBit
        self.log.warning("nPixMasked DETECTED 1: %d", nPixMasked)
        if 1:  # not self.config.doExtraMaskingForBackground
            # Measure a detection maks to faint levels without applying the tempWide
            # background subtraction.  This will be OR-ed with the final catalog detection
            # mask for the final background reestimation step in order to avoid severe
            # oversubtraction.
            inExtraMask = True
            maxIterExtraMask = 8
            for nIterExtraMask in range(maxIterExtraMask):
                tmpExp = exposure.clone()
                psf = self.getPsf(tmpExp, sigma=sigma)
                tmpConvolveResultsTemp = self.convolveImage(tmpExp.maskedImage, psf, doSmooth=doSmooth)
                tmpMiddle = tmpConvolveResultsTemp.middle
                tmpSigma = tmpConvolveResultsTemp.sigma
                # if 0:  # not self.config.doThresholdScaling:
                if nIterExtraMask == 0:
                    tmpWidePosFactor = 0.8  # 1.0
                    tmpWideNegFactor = 20.0
                tmpPrelim = self.applyThreshold(
                    tmpMiddle, tmpExp.maskedImage.getBBox(),
                    factor=tmpWidePosFactor, factorNeg=tmpWideNegFactor
                )
                self.finalizeFootprints(
                    tmpExp.maskedImage.mask, tmpPrelim, tmpSigma,
                    factor=tmpWidePosFactor, factorNeg=tmpWideNegFactor
                )
                tmpFaintMask = tmpExp.mask

                # Check that not too many pixels got masked.
                badPixelMask = lsst.afw.image.Mask.getPlaneBitMask(["NO_DATA", "BAD"])

                nOrigGoodPix = np.sum(tmpExp.maskedImage.mask.array & badPixelMask == 0)
                posPixelMask = lsst.afw.image.Mask.getPlaneBitMask(["DETECTED"])

                nOrigPixDetPos = np.sum((exposure.maskedImage.mask.array & posPixelMask != 0)
                                       & (exposure.maskedImage.mask.array & badPixelMask == 0))
                self.log.info("Number (%) of catalog DETECTED pix: {} ({:.1f}%)".
                              format(nOrigPixDetPos, 100*nOrigPixDetPos/nOrigGoodPix))
                nTmpGoodPix = np.sum(tmpExp.maskedImage.mask.array & badPixelMask == 0)
                nTmpPixDetPos = np.sum((tmpExp.maskedImage.mask.array & posPixelMask != 0)
                                       & (tmpExp.maskedImage.mask.array & badPixelMask == 0))
                self.log.info("Number (%) of extra DETECTED pix: {} ({:.1f}%)".
                              format(nTmpPixDetPos, 100*nTmpPixDetPos/nTmpGoodPix))
                if nTmpPixDetPos/nTmpGoodPix > 0.95:
                    tmpWidePosFactor *= 1.4
                    tmpWideNegFactor *= 1.4
                    self.log.warning("Total fraction of detected pixels (%.2f) greater than max "
                                     "allowed (%.2f).  Increasing threshold to %.2f (+ve); %.2f (-ve) "
                                     "and rerunning.",
                                     (nTmpPixDetPos + nTmpPixDetNeg)/nTmpGoodPix, 0.9, tmpWidePosFactor,
                                     tmpWideNegFactor)
                else:
                    self.log.warning("Exiting extra mask loop at iteration: %d", nIterExtraMask)
                    break

        if self.config.reEstimateBackground:
            tmpMaskedImage = maskedImage.clone()
            tmpMaskedImage.mask.array |= tmpFaintMask.array
            adaptBackgroundBinSize = max(adaptBackgroundBinSize, self.config.background.binSize)
            if 1:  # adaptBackgroundBinSize > 0:
                inAdaptBackground = True
                while inAdaptBackground:
                    if adaptBackgroundBinSize != self.config.background.binSize:
                        self.log.warning("Adjusting background reestimation binSize from %d to %d",
                                         self.config.background.binSize, adaptBackgroundBinSize)
                    adaptiveReEstimateBackgroundConfig = SubtractBackgroundConfig()
                    adaptiveReEstimateBackgroundConfig.ignoredPixelMask = [
                        "BAD", "EDGE", "DETECTED", "DETECTED_NEGATIVE", "NO_DATA", "SAT"
                    ]
                    adaptiveReEstimateBackgroundConfig.binSize = adaptBackgroundBinSize
                    adaptiveReEstimateBackgroundConfig.useApprox = False
                    adaptiveReEstimateBackgroundTask = SubtractBackgroundTask(
                        config=adaptiveReEstimateBackgroundConfig
                    )
                    noDatMaskBit = tmpMaskedImage.mask.getPlaneBitMask(["NO_DATA"])
                    noDataMask = tmpMaskedImage.mask.array & maskBit != 0

                    tmpBg = adaptiveReEstimateBackgroundTask.fitBackground(tmpMaskedImage)
                    tmpBgMedian = np.nanmedian(tmpBg.getImageF().array[~noDataMask])
                    imageArea = np.sqrt(tmpMaskedImage.getBBox().getArea())
                    percentile = 99
                    tmpBgPercentile99 = np.percentile(tmpBg.getImageF().array[~noDataMask], percentile)
                    self.log.warning("%d percentile bg = %.2f (median = %.2f) for binSize = %d",
                                     percentile, tmpBgPercentile99, tmpBgMedian, adaptBackgroundBinSize)
                    percentile = 1
                    tmpBgPercentile1 = np.percentile(tmpBg.getImageF().array[~noDataMask], percentile)
                    self.log.warning("%d percentile bg = %.2f for binSize = %d",
                                     percentile, tmpBgPercentile1, adaptBackgroundBinSize)
                    self.log.warning("99/1 percentile range: %.2f",
                                     tmpBgPercentile99/ tmpBgPercentile1)
                    self.log.warning("abs(tmpBg99/tmpBg1) > 2.0: %s",
                                     abs(tmpBgPercentile99/tmpBgPercentile1) > 2.0)
                    if (tmpBgPercentile99 > 10.0  # and tmpBgPercentile1 > -30.0
                        and abs(tmpBgPercentile99/tmpBgPercentile1) > 2.0):
                        adaptBackgroundBinSize += deltaBinSize
                        if tmpBgPercentile99 > 20.0 and adaptBackgroundBinSize**2.0 < 0.5*imageArea:
                            # adaptBackgroundBinSize += self.config.background.binSize
                            adaptBackgroundBinSize += deltaBinSize  # self.config.background.binSize
                    else:
                        inAdaptBackground = False
                        bg = tmpBg
                    if adaptBackgroundBinSize >= imageArea:
                        inAdaptBackground = False
                        bg = tmpBg

                self.log.info("Resubtracting the background after object detection (median background "
                              "value = %.2f)", np.median(bg.getImageF().array[~noDataMask]))
                maskedImage -= bg.getImageF(adaptiveReEstimateBackgroundConfig.algorithm,
                                            adaptiveReEstimateBackgroundConfig.undersampleStyle)

                actrl = bg.getBackgroundControl().getApproximateControl()
                results.background.append((bg, getattr(lsst.afw.math.Interpolate,
                                                       adaptiveReEstimateBackgroundConfig.algorithm),
                                    bg.getAsUsedUndersampleStyle(), actrl.getStyle(), actrl.getOrderX(),
                                    actrl.getOrderY(), actrl.getWeighting()))
            else:
                self.reEstimateBackground(maskedImage, results.background)
            # maskedImage.mask = maskOrig

        self.display(exposure, results, middle)

        # Re-do the background tweak after any temporary backgrounds have
        # been restored.
        #
        # But we want to keep any large-scale background (e.g., scattered
        # light from bright stars) from being selected for sky objects in
        # the calculation, so do another detection pass without either the
        # local or wide temporary background subtraction; the DETECTED
        # pixels will mark the area to ignore.

        # The following if/else is to workaround the fact that it is
        # currently not possible to persist an empty BackgroundList, so
        # we instead set the value of the backround tweak to 0.0 if
        # doBackgroundTweak is False and call the tweakBackground function
        # regardless to get at least one background into the list (do we
        # need a TODO here?).
        if self.config.doBackgroundTweak:
            originalMask = maskedImage.mask.array.copy()
            try:
                self.clearMask(exposure.mask)
                convolveResults = self.convolveImage(maskedImage, psf, doSmooth=doSmooth)
                # Don't use factorNeg if the image has had its background
                # subtracted after source detection.
                tweakFactorNeg = None if self.config.reEstimateBackground else factorNeg
                tweakDetResults = self.applyThreshold(convolveResults.middle, maskedImage.getBBox(),
                                                      factor=factor, factorNeg=tweakFactorNeg)
                self.finalizeFootprints(maskedImage.mask, tweakDetResults, sigma, factor=factor,
                                        factorNeg=tweakFactorNeg)
                bgLevel = self.calculateThreshold(exposure, seed, sigma=sigma, minFractionSourcesFactor=0.5,
                                                  isBgTweak=True).additive
                if self.config.minBackgroundTweak:
                    minBackgroundTweak = self.config.minBackgroundTweak
                    # Increase the minimum bg tweak allowed if the factorNeg indicates image
                    # was very oversubtracted.
                    if factorNeg > 5*factor:
                        if factorNeg > 8*factor:
                            minBackgroundTweak *= 3.0
                        else:
                            minBackgroundTweak *= 2.0
                        self.log.warning("All evidence suggests the image is very oversubtracted. "
                                         "Allowing for a larger corection (%.2f), than that set in "
                                         "config.minBackgroundTweak (%.2f).", minBackgroundTweak,
                                         self.config.minBackgroundTweak)
                    if bgLevel < minBackgroundTweak:
                        self.log.warning("Measured background tweak (%.2f) is outside [min, max] bounds "
                                         "[%.2f, %.2f].  Setting tweak to lower limit: %.2f.", bgLevel,
                                         minBackgroundTweak, self.config.maxBackgroundTweak,
                                         minBackgroundTweak)
                        bgLevel = minBackgroundTweak
                if self.config.maxBackgroundTweak and bgLevel > self.config.maxBackgroundTweak:
                    self.log.warning("Measured background tweak (%.2f) is outside [min, max] bounds "
                                     "[%.2f, %.2f].  Setting tweak to upper limit: %.2f.", bgLevel,
                                     self.config.minBackgroundTweak, self.config.maxBackgroundTweak,
                                     self.config.maxBackgroundTweak)
                    bgLevel = self.config.maxBackgroundTweak
            finally:
                maskedImage.mask.array[:] = originalMask
        else:
            bgLevel = 0.0
        self.tweakBackground(exposure, bgLevel, results.background)

        return results

    def tweakBackground(self, exposure, bgLevel, bgList=None):
        """Modify the background by a constant value

        Parameters
        ----------
        exposure : `lsst.afw.image.Exposure`
            Exposure for which to tweak background.
        bgLevel : `float`
            Background level to remove
        bgList : `lsst.afw.math.BackgroundList`, optional
            List of backgrounds to append to.

        Returns
        -------
        bg : `lsst.afw.math.BackgroundMI`
            Constant background model.
        """
        if bgLevel != 0.0:
            self.log.info("Tweaking background by %.3f to match sky photometry", bgLevel)
        exposure.image -= bgLevel
        bgStats = lsst.afw.image.MaskedImageF(1, 1)
        bgStats.set(bgLevel, 0, bgLevel)
        bg = lsst.afw.math.BackgroundMI(exposure.getBBox(), bgStats)
        bgData = (bg, lsst.afw.math.Interpolate.LINEAR, lsst.afw.math.REDUCE_INTERP_ORDER,
                  lsst.afw.math.ApproximateControl.UNKNOWN, 0, 0, False)
        if bgList is not None:
            bgList.append(bgData)
        return bg

    def _computeBrightDetectionMask(self, maskedImage, convolveResults):
        """Perform an initial bright source detection pass.

        Perform an initial bright object detection pass using a high detection
        threshold. The footprints in this pass are grown significantly more
        than is typical to account for wings around bright sources. The
        negative polarity detections in this pass help in masking severely
        over-subtracted regions.

        A maximum fraction of masked pixel from this pass is ensured via
        the config ``brightMaskFractionMax``. If the masked pixel fraction is
        above this value, the detection thresholds here are increased by
        ``bisectFactor`` in a while loop until the detected masked fraction
        falls below this value.

        Parameters
        ----------
        maskedImage : `lsst.afw.image.MaskedImage`
            Masked image on which to run the detection.
        convolveResults :  `lsst.pipe.base.Struct`
            The results of the self.convolveImage function with attributes:

            ``middle``
                Convolved image, without the edges
               (`lsst.afw.image.MaskedImage`).
            ``sigma``
                Gaussian sigma used for the convolution (`float`).

        Returns
        -------
        brightDetectedMask : `numpy.ndarray`
            Boolean array representing the union of the bright detection pass
            DETECTED and DETECTED_NEGATIVE masks.
        brightFactorNeg : `float`
            Factor applied to the threshold for negative polarity detections.
            This can get altered significantly in background over-subtracted
            images and is useful to know for subsequent steps in the dynamic
            detection.
        """
        # Initialize some parameters.
        brightFactorPos = (
            self.config.prelimThresholdFactor*self.config.brightMultiplier
        )
        brightFactorNeg = self.config.brightNegFactor
        brightMaskFractionMax = self.config.brightMaskFractionMax
        # Set a lower max value tolerated for negative detection mask fraction.
        brightMaskNegFractionMax = max(0.3, 0.75*brightMaskFractionMax)

        badPixelMask = lsst.afw.image.Mask.getPlaneBitMask(["NO_DATA", "BAD"])
        nGoodPix = np.sum(maskedImage.mask.array & badPixelMask == 0)

        # Loop until masked fraction is smaller than
        # brightMaskFractionMax, increasing the thresholds by
        # config.bisectFactor on each iteration (rarely necessary
        # for current defaults).
        for nIter in range(self.config.brightDetectionIterMax):
            self.clearMask(maskedImage.mask)
            prelimBright = self.applyThreshold(convolveResults.middle, maskedImage.getBBox(),
                                               factor=brightFactorPos, factorNeg=brightFactorNeg)
            self.finalizeFootprints(
                maskedImage.mask, prelimBright, convolveResults.sigma*self.config.brightGrowFactor,
                factor=brightFactorPos, factorNeg=brightFactorNeg
            )
            # Check that not too many pixels got masked.
            detectedPosPixelMask = lsst.afw.image.Mask.getPlaneBitMask(["DETECTED"])
            detectedNegPixelMask = lsst.afw.image.Mask.getPlaneBitMask(["DETECTED_NEGATIVE"])
            badPixelMask = lsst.afw.image.Mask.getPlaneBitMask(["NO_DATA", "BAD"])
            nPixDetPos = np.sum((maskedImage.mask.array & detectedPosPixelMask != 0)
                                & (maskedImage.mask.array & badPixelMask == 0))
            nPixDetNeg = np.sum((maskedImage.mask.array & detectedNegPixelMask != 0)
                                & (maskedImage.mask.array & badPixelMask == 0))
            self.log.info("Number (%) of bright DETECTED pix: {} ({:.1f}%)".
                          format(nPixDetPos, 100*nPixDetPos/nGoodPix))
            self.log.info("Number (%) of bright DETECTED_NEGATIVE pix: {} ({:.1f}%)".
                          format(nPixDetNeg, 100*nPixDetNeg/nGoodPix))

            if nPixDetPos/nGoodPix > brightMaskFractionMax or nPixDetNeg/nGoodPix > brightMaskNegFractionMax:
                if nIter == self.config.brightDetectionIterMax - 1:
                    self.log.warning("Reached maximum number of iterations and still have too high "
                                     "detected mask fractions in bright detection pass.  Image is "
                                     "likely mostly masked with BAD or NO_DATA or \"bad\" in some "
                                     "other respect (so expected to likely fail further downstream).")
                    break
                if nPixDetPos/nGoodPix > brightMaskFractionMax:
                    brightFactorPos *= self.config.bisectFactor
                    self.log.warning("Too high a fraction (%.2f > %.2f) of pixels were masked as "
                                     "DETECTED with current \"bright\" detection round thresholds "
                                     "(at nIter = %d). Increasing to a factor of %.2f and trying again.",
                                     nPixDetPos/nGoodPix, brightMaskFractionMax, nIter, brightFactorPos)
                if nPixDetNeg/nGoodPix > brightMaskNegFractionMax:
                    extraFactorNeg = 1.2
                    if nPixDetNeg/nGoodPix > min(0.98, 1.25*brightMaskNegFractionMax):
                        if nIter == 0:
                            extraFactorNeg = 3.0
                        elif nPixDetNeg/nGoodPix > 0.9999:
                            extraFactorNeg = 1.8
                        else:
                            extraFactorNeg = 1.5
                    brightFactorNeg *= self.config.bisectFactor*extraFactorNeg
                    self.log.warning("Too high a fraction (%.2f > %.2f) of pixels were masked as "
                                     "DETECTED_NEGATIVE with current \"bright\" detection round thresholds "
                                     "(at nIter = %d). Increasing to a factor of %.2f and trying again.",
                                     nPixDetNeg/nGoodPix, brightMaskNegFractionMax, nIter, brightFactorNeg)
            else:
                break

        # Save the mask planes from the "bright" detection round, then
        # clear them before moving on to the "prelim" detection phase.
        brightDetectedMask = (maskedImage.mask.array
                              & maskedImage.mask.getPlaneBitMask(["DETECTED", "DETECTED_NEGATIVE"]))
        self.clearMask(maskedImage.mask)
        return brightDetectedMask, brightFactorNeg


def countMaskedPixels(maskedIm, maskPlane):
    """Count the number of pixels in a given mask plane.

    Parameters
    ----------
    maskedIm : `lsst.afw.image.MaskedImage`
        Masked image to examine.
    maskPlane : `str`
        Name of the mask plane to examine.

    Returns
    -------
    nPixMasked : `int`
        Number of pixels with ``maskPlane`` bit set.
    """
    maskBit = maskedIm.mask.getPlaneBitMask(maskPlane)
    nPixMasked = np.sum(np.bitwise_and(maskedIm.mask.array, maskBit))/maskBit
    return nPixMasked
