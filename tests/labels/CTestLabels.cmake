# GENERATED FILE - do not edit by hand.
# Regenerate with: python3 scripts/generate-ctest-labels.py
# Labels policy lives in that script; CI fails on a stale copy.

set_tests_properties(
    AccretionDiskTest.ISCO_Schwarzschild
    AccretionDiskTest.NonFiniteConfigurationFailsClosedWithoutRewritingTheRequest
    AccretionDiskTest.OuterEdgeInsideDerivedIscoFailsClosed
    AccretionDiskTest.ExplicitInnerEdgeCannotEnterTheUnstableOrbitDomain
    AccretionDiskTest.ShakuraSunyaevProfileHasZeroTorqueEdgeAndDeclaredScale
    AccretionDiskTest.ISCO_ExtremalKerr_Prograde
    AccretionDiskTest.ISCO_ExtremalKerr_Retrograde
    AccretionDiskTest.ISCO_ModerateSpin
    AccretionDiskTest.TemperatureProfileShape
    AccretionDiskTest.TemperatureScalingWithMass
    AccretionDiskTest.DiskBoundaries
    AccretionDiskTest.SpectralEmission
    AccretionDiskTest.FluxProfile
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    AlcubierreMetricTests.MetricSymmetry
    AlcubierreMetricTests.LorentzianSignature
    AlcubierreMetricTests.ReducesToMinkowskiOutside
    AlcubierreMetricTests.ShiftVectorAtCentre
    AlcubierreMetricTests.GttAtCentre
    AlcubierreMetricTests.SpatialComponentsFlat
    AlcubierreMetricTests.AnalyticInverseMatchesExactUnitDeterminantBlock
    AlcubierreMetricTests.EulerianWarpWallEnergyMatchesEinsteinConstraint
    AlcubierreMetricTests.ShapeFunctionAtCentre
    AlcubierreMetricTests.ShapeFunctionFarField
    AlcubierreMetricTests.ShapeFunctionMonotoneDecrease
    AlcubierreMetricTests.ShapeFunctionDerivativeFinite
    AlcubierreMetricTests.SubluminalConstruction
    AlcubierreMetricTests.SuperluminalConstruction
    AlcubierreMetricTests.SetParameterMatchesTheOperatorVelocityDomain
    AlcubierreMetricTests.DirectMetricRejectsUnresolvedProfiles
    AlcubierreMetricTests.NoNaNAtBubbleWall
    AlcubierreMetricTests.NoNaNAtOrigin
    AlcubierreMetricTests.BubblePositionUpdate
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    AlignmentAuthority.CompiledReceiptMatchesTheStagedRuntimeAuthority
    PROPERTIES LABELS "Mandatory;Operational"
)

set_tests_properties(
    AnalyticValidationTest.PhotonSphereSchwarzschildExact
    AnalyticValidationTest.PhotonSphereKerrPrograde
    AnalyticValidationTest.PhotonSphereKerrRetrograde
    AnalyticValidationTest.ISCOSchwarzschildExact
    AnalyticValidationTest.ISCOKerrPrograde
    AnalyticValidationTest.ISCONearExtremal
    AnalyticValidationTest.PageThorneFluxMatchesIndependentQuadrature
    AnalyticValidationTest.PageThorneTemperatureHasZeroTorqueInnerEdge
    AnalyticValidationTest.TruncatedPageThorneDiskUsesDeclaredZeroTorqueEdge
    AnalyticValidationTest.PageThorneFluxApproachesNewtonianCubicFalloff
    AnalyticValidationTest.MalformedBeamEscapeDomainFailsClosed
    AnalyticValidationTest.MalformedIntegratorControlsFailClosedBeforeIntegration
    AnalyticValidationTest.SymplecticChartExitAndNullProjectionFailureRemainDistinct
    AnalyticValidationTest.NearExtremalKerrConservesEnergyAngularMomentumAndCarter
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    AnalyticValidationTests.SchwarzschildHorizonRadius
    AnalyticValidationTests.SchwarzschildISCO
    AnalyticValidationTests.KerrHorizonRadius
    AnalyticValidationTests.KerrISCOPrograde
    AnalyticValidationTests.KerrISCODecreaseWithSpin
    AnalyticValidationTests.KerrErgosphereAtEquator
    AnalyticValidationTests.KerrErgosphereAtPole
    AnalyticValidationTests.KerrReducesToSchwarzschildAtZeroSpin
    AnalyticValidationTests.AsymptoticFlatness
    AnalyticValidationTests.SchwarzschildKretschmannScalar
    AnalyticValidationTests.KretschmannMonotonicDecrease
    AnalyticValidationTests.HorizonMetricDegeneracy
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    BeamPropagationTest.BeamInitialisation
    BeamPropagationTest.JacobianDeterminantFlat
    BeamPropagationTest.BeamGeometryExtraction
    BeamPropagationTest.OrientationDescribesOutputEllipseRatherThanInputBasis
    BeamPropagationTest.CausticDetection
    BeamPropagationTest.BeamIntegrationStep
    BeamPropagationTest.SchwarzschildRadialCongruenceMatchesClosedFormToOnePartPerMillion
    BeamPropagationTest.SchwarzschildCircularPhotonCongruenceMatchesClosedFormToOnePartPerMillion
    BeamPropagationTest.HorizonTermination
    BeamPropagationTest.ConversionRoundTrip
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    BloomFilterTests.DisabledBloomLeavesBufferUnchanged
    BloomFilterTests.ZeroIntensityBloomLeavesUnchanged
    BloomFilterTests.BrightPixelsCauseBloom
    BloomFilterTests.PointResponseIsRadialAndPreservesEnergyAtEdges
    BloomFilterTests.RollingRowsMatchDirectTwoDimensionalConvolution
    BloomFilterTests.ParallelBandsKeepExactPixelsAcrossRingWrapAndPartialRows
    BloomFilterTests.ExposureAppliesBeforeThresholdAndConservesEnergy
    BloomFilterTests.SpreadScalesWithResolution
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    BuildGateAuthority.ReleaseReceiptBindsEveryInstalledProductAtInitialisation
    PROPERTIES LABELS "Mandatory;Operational"
)

set_tests_properties(
    CameraContinuousProjection.OpticalRollRotatesPupilAndAllFourColumns
    CameraContinuousProjection.RolledFixedPupilAndOffsetProbesAgreeAcrossFilm
    CameraContinuousProjection.GeometryAndDifferentialAcrossOutputCrop
    CameraContinuousProjection.FixedPupilAndObserverArePreserved
    CameraContinuousProjection.EquirectangularSeamPolesAndSolidAngle
    CameraContinuousProjection.FisheyeCropMaskCentreAndAntipodalRim
    CameraContinuousProjection.RefinementDeclinesLostCoordinatesAndDirections
    CameraContinuousProjection.AngularProjectionPreservesGeometricZerosForDetectorOffsets
    CameraContinuousProjection.CropTranslationDoesNotRenormalizeOrMaskProjection
    CameraContinuousProjection.OriginalPacketsKeepLegacyValuesWithExplicitSmoothRoundoff
    CameraContinuousProjection.InvalidAndUnsupportedProjectionPublishesNoRay
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    CameraFactoryTest.CreatePinhole
    CameraFactoryTest.CreateThinLens
    CameraFactoryTest.CreateFisheye
    CameraFactoryTest.MalformedLensValueFailsClosed
    CameraFactoryTest.ConfigPassthrough
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    CameraFilmDifferential.IndependentGeometryAndActualRayStencils
    CameraFilmDifferential.PerspectiveAndFixedPupilSolidAngleLaws
    CameraFilmDifferential.EquidistantCentreLimitAndAntipodalMask
    CameraFilmDifferential.PixelUnitsAndIntegratedRectangleSolidAngle
    CameraFilmDifferential.PreservesNominalRaysAndExistingOrientationSemantics
    CameraFilmDifferential.GovernedFourSampleLaunchAndSingleObserverBoost
    CameraFilmDifferential.CustomCameraDeclinesUnavailableDifferential
    CameraFilmDifferential.FullLaunchDifferentiatesDisplacedMovingKerrObserver
    CameraFilmDifferential.FilmColumnsRecoverAngularScreenAndPinholeHasNoPupilColumns
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    CameraSampling.SequenceDoesNotCollapseFilmAndPupilDimensions
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    CameraSequence.ShotLightingInheritsClearsAndRestoresIndependentSources
    CameraSequence.OuterDiskClockUsesTheConfiguredAnnulus
    CameraSequence.RollingShutterOffsetsAndLimits
    CameraSequence.ScanReversalUsesPlaybackTimeAndRestoresShotDefaults
    CameraSequence.ScanTracksValidateJointPoseBudgetAtEveryCountChange
    CameraSequence.ThermalAndAtmosphereCurvesSampleEveryPhaseAndResetAtCuts
    CameraSequence.SpatialSamplingUsesFrameCentreAndResetsAtCuts
    CameraSequence.UnwrappedFilmRollSamplesShutterAndResetsAtCuts
    CameraSequence.IndependentSkyTracksKeepTurnsAndResetAtCuts
    CameraSequence.DirectVulkanAcceptsFilmAndSkyTracksWithinSceneLimits
    CameraSequence.SkyOrientationPullsBackFixedCartesianAxesInReverseOrder
    CameraSequence.EmissionRingsShareRetimedShutterClockAndInterpolateAfterTimeSampling
    CameraSequence.DiskSpotClockSpansCutsAndShutterSubframes
    CameraSequence.SceneClockRetimesEveryPhaseButLeavesSamplingOnPlaybackTime
    CameraSequence.IndependentCameraAndGradeClocksRespectScansAndCuts
    CameraSequence.OnlyRetimedGroupsMayUseExtendedSourceKeys
    CameraSequence.RetimeDiskIndependentlyAtEachShutterSample
    CameraSequence.DiskSpotsShareOneClockAndCombineOnlyExcessFlux
    CameraSequence.DiskSpotAdvectsAtLocalRateAndSamplesEmissionTimeKeys
    CameraSequence.IndependentAbsoluteTracksKeepEndpointsAndCutExactly
    CameraSequence.IndependentVelocityTracksCanInvalidateIntermediateFrame
    CameraSequence.AnimatedShutterUsesLocalCentreForCameraAndDisk
    CameraSequence.ShutterTracksRejectInvalidIntervalsAndProfileResizing
    CameraSequence.ShutterMidpointsUseFractionalAbsoluteTime
    CameraSequence.WeightedShutterSamplesShareCameraAndDiskTiming
    CameraSequence.CutsKeepLocalTracksOpticsAndShuttersIndependent
    CameraSequence.LateShutterSamplesExactlyReproduceStandaloneShot
    CameraSequence.PhysicalCutsResetAtBoundariesAndKeepEveryPhaseOnOneMetric
    CameraSequence.ShotsAcceptRetrogradeSpin
    CameraSequence.RejectsAmbiguousOrInvalidShotLists
    CameraSequence.MonotoneRunsShareSpeedOnUnevenKeysAndStopAtTurns
    CameraSequence.BezierControlsUsePhysicalValuesAtFractionalTime
    CameraSequence.RejectsAmbiguousOrUnrepresentedPrograms
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    CaptureSurfaceTests.SchwarzschildHorizonIsCaptured
    CaptureSurfaceTests.KerrOblateHorizonUsesKerrRadius
    CaptureSurfaceTests.HorizonlessSpacetimesNeverCapture
    CaptureSurfaceTests.CheckTerminationUsesCartesianNormAndCapture
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    CelestialTangentBasis.RepresentedOrderingSurvivesNormalisationAcrossPrecisions
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ChargedReference.ExteriorChartShiftMatchesIndependentQuadrature
    ChargedReference.SphericalRadialCaptureMatchesExactAffineAndTangent
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ChristoffelTests.FlatSpaceChristoffelAllZero
    ChristoffelTests.TorsionFreeSymmetry
    ChristoffelTests.SphericalGammaRThetaTheta
    ChristoffelTests.SphericalGammaThetaRTheta
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    Cie1931ObserverAuthority.FitIsBoundedAgainstOfficialCieDatasetAcrossRepresentedBand
    Cie1931ObserverAuthority.HostSpectralFacadesEvaluateTheirActualWavelengths
    Cie1931ObserverAuthority.UnrepresentedWavelengthsFailClosed
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ColourGradingTests.IdentityParametersPreserveValues
    ColourGradingTests.ZeroSaturationProducesGrey
    ColourGradingTests.OutputClamped
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    CommandRouter.UnknownCommandReturnsFailure
    CommandRouter.NoCommandStillPrintsHelpSuccessfully
    CommandRouter.ShortHelpAndHelpCommandShowUsage
    CommandRouter.InfoMetricsMarksCosmologicalMetricsExperimental
    CommandRouter.ExplicitMissingConfigPropagatesFailure
    CommandRouter.OnlyRenderingCommandLinesStartRenderer
    CommandRouter.FirstInterruptCancelsUntilTheScopeEnds
    CommandRouter.InfoRejectsEmptyAndSurplusArguments
    CommandRouter.ConfigRejectsMalformedSubcommandArguments
    PROPERTIES LABELS "Mandatory;Operational"
)

set_tests_properties(
    ConfigEnvironment.IntegerOverridesApplied
    ConfigEnvironment.MetricOverridesApplyIdentityAwareMassDefault
    ConfigEnvironment.BooleanOverrideParsed
    ConfigEnvironment.ColorModeOverrideApplied
    ConfigEnvironment.MalformedIntegerDeclines
    ConfigEnvironment.TrailingNumericGarbageDeclines
    ConfigEnvironment.NonFiniteNumberDeclines
    ConfigEnvironment.MalformedBooleanDeclines
    ConfigEnvironment.FailedOverrideLeavesConfigurationUnchanged
    PROPERTIES LABELS "Mandatory;Operational"
)

set_tests_properties(
    ConfigLoading.ExplicitMissingFileDeclines
    ConfigLoading.NonAsciiNarrowPathLoads
    ConfigLoading.MalformedJsonDeclinesWithoutDefaults
    ConfigLoading.UnknownNestedFieldDeclines
    ConfigLoading.UnknownTopLevelFieldDeclines
    ConfigLoading.DuplicateFieldsDeclineInsteadOfUsingParserOrder
    ConfigLoading.ValidateCommandUsesTheSameStrictParserAsStartup
    ConfigLoading.IntegerSettingsRejectFractionsAndBooleans
    ConfigLoading.InvalidKnownValueDeclines
    ConfigLoading.ValidPartialFileMergesOverDefaults
    ConfigLoading.MetricNameAloneSelectsUsableDiskAndLambda
    ConfigLoading.PointCatalogueSurvivesLoadingSavingAndSessionProjection
    ConfigLoading.PointCatalogueRejectsChangedIntegerIdentitiesAndUnknownFields
    ConfigLoading.SaveDeclinesWhenParentCannotBeCreated
    ConfigLoading.SaveDeclinesInvalidConfiguration
    PROPERTIES LABELS "Mandatory;Operational"
)

set_tests_properties(
    ConfigSchema.SkyFileIsWrittenOnlyWhenChosen
    ConfigSchema.DefaultsRoundTripThroughJson
    ConfigSchema.LegacyFieldSpellingsParse
    ConfigSchema.PartialPointCatalogueKeepsCanonicalDefaults
    ConfigSchema.PartialJsonKeepsDefaultsForOmittedFields
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ConfigValidation.DefaultConfigurationIsValid
    ConfigValidation.PointCatalogueUsesTheTypedRendererDomainAndRequiresItsMode
    ConfigValidation.WidthBelowMinimumRejected
    ConfigValidation.NonPowerOfTwoTileSizeRejected
    ConfigValidation.UnknownMetricNameRejected
    ConfigValidation.KnownMetricAliasAccepted
    ConfigValidation.SpinAboveNearExtremalRejected
    ConfigValidation.RotatingLambdaRejected
    ConfigValidation.ObserverInsidePoleBufferRejected
    ConfigValidation.UnknownTonemapperRejected
    ConfigValidation.AcesFitIsExplicitAndBareAcesIsRejected
    ConfigValidation.VulkanBackendNameAccepted
    ConfigValidation.UnknownBackendNameRejected
    ConfigValidation.CpuBackendAccepted
    ConfigValidation.NonFiniteValuesAreRejected
    ConfigValidation.UnknownOutputExtensionIsRejected
    ConfigValidation.UnrepresentedNarrowbandEmissionDeclines
    ConfigValidation.NegativeSpinIsARetrogradeKerrDiskOnly
    ConfigValidation.BolometricDiskLookIsAccepted
    ConfigValidation.TurbulenceRequiresVolumeAndSpectralCoronaDeclines
    ConfigValidation.UnimplementedDenoiserRequestIsRejected
    ConfigValidation.ObserverAzimuthRangeIsValidated
    ConfigValidation.CameraWorldlineAndLensAreValidated
    ConfigValidation.FeatureSpecificControlsRequireTheirOwningModels
    ConfigValidation.MetricMassAndObserverCoordinateRadiusAreIdentityAware
    ConfigValidation.DeSitterRequestsEnforcePositiveLambdaAndSubNariaiBlackHole
    ConfigValidation.PolarisationRequiresRepresentedThinBlackHoleDisk
    ConfigValidation.MotionBlurAndWormholeTopologyHaveExplicitOperatorBoundaries
    ConfigValidation.DiskRequestDeclinesForEveryMetricWithoutAnEmissionModel
    ConfigValidation.RayBundlesRejectMetricsWithoutStationaryCurvatureTransport
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ConservationLawTests.NullConditionPreservedSchwarzschild
    ConservationLawTests.NullConditionPreservedKerr
    ConservationLawTests.KillingEnergyConservedSchwarzschild
    ConservationLawTests.KillingEnergyConservedKerr
    ConservationLawTests.KillingAngularMomentumConservedSchwarzschild
    ConservationLawTests.KillingAngularMomentumConservedKerr
    ConservationLawTests.AllConservedQuantitiesSchwarzschild
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    Contracts.SatisfiedContractsPassSilently
    Contracts.AxiomIsNeverEvaluated
    Contracts.LanguageCapabilitiesDistinguishNativeFeaturesFromSubstitutes
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ContractsDeathTest.EnforcedPreconditionViolationTerminates
    ContractsDeathTest.EnforcedAssertionViolationTerminates
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ConversionTests.ToVec4dFromFloats
    ConversionTests.ToFloat4RoundTrip
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    CoordinateTransformTests.RoundTripBLCartesian_Equator
    CoordinateTransformTests.RoundTripBLCartesian_NearPole
    CoordinateTransformTests.RoundTripBLCartesian_FarField
    CoordinateTransformTests.RoundTripBLCartesian_NearHorizon
    CoordinateTransformTests.RoundTripKerrSchild_LowSpin
    CoordinateTransformTests.RoundTripKerrSchild_ModerateSpin
    CoordinateTransformTests.RoundTripKerrSchild_HighSpin
    CoordinateTransformTests.KerrDiskRadiusIsSpheroidalNotCylindrical
    CoordinateTransformTests.KerrRadiusPreservesExactZeroAndScaleCovariance
    CoordinateTransformTests.RoundTripKerrSchild_NearPole
    CoordinateTransformTests.JacobianDeterminant_Equator
    CoordinateTransformTests.JacobianDeterminant_MidLatitude
    CoordinateTransformTests.VectorTransformRoundTrip
    CoordinateTransformTests.OriginHandling
    CoordinateTransformTests.PhiWrapping
    CoordinateTransformTests.NorthPoleCoordinates
    CoordinateTransformTests.SouthPoleCoordinates
    CoordinateTransformTests.KerrOblateSpheroidal
    CoordinateTransformTests.KerrSolveR_Accuracy
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    CoupledTransport.MinimumStepCriticalColumnsMatchIndependentRefinedFlow
    CoupledTransport.OriginalCriticalLaunchesHavePhysicalFatesOrExplicitWorkExhaustion
    CoupledTransport.FlatFourColumnsUseActualProjectedAndInteriorTrials
    CoupledTransport.CameraColumnUnitsPreserveTheJointErrorDecision
    CoupledTransport.PhysicalCameraColumnsReachTheLiveCpuSourceMap
    CoupledTransport.NonfiniteColumnsAndUnrepresentedInteriorDeclineWithoutCommit
    CoupledTransport.EndpointAndZeroFractionIncludeEventTimeVariation
    CoupledTransport.FixedAffineEndpointsPreserveSmallCovariantColumns
    CoupledTransport.EveryCanonicalColumnCanRejectProjectedAndInteriorCurvedError
    CoupledTransport.AcceptedIncrementsKeepRefinedEventDerivativesTranslationInvariant
    CoupledTransport.SkyMapIsIndependentOfPhysicalBundleOutputAndWorkLimitDeclines
    CoupledTransport.CapturedKerrBeamMatchesNeighboursAndStepRefinement
    CoupledTransport.PhysicalEventVariationRetainsArrivalPositionWithoutDenseAccelerationNoise
    CoupledTransport.OriginalKerrDiskEventMatchesIndependentNeighboursAndRefinement
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    CpuGeodesicReferenceTests.CPUBaselineSchwarzschildEscaping
    CpuGeodesicReferenceTests.CPUBaselineSchwarzschildHorizon
    CpuGeodesicReferenceTests.CPUBaselineKerrPrograde
    CpuGeodesicReferenceTests.ParityToleranceSpecification
    CpuGeodesicReferenceTests.ReferenceRayGridGeneration
    CpuGeodesicReferenceTests.ReferenceRaysCoverImpactParameters
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    CpuJacobiOracle.TidalContractionMatchesAnalyticSchwarzschildAtMatchedEvents
    CpuJacobiOracle.CurvatureScalarMatchesAnalyticKerrOffEquator
    CpuJacobiOracle.RadialPointSourceCongruenceMatchesClosedForm
    CpuJacobiOracle.FlatScreenEllipseRetainsAnisotropyAndScale
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    CpuTraceBoundary.RetainedQuarticEventsKeepOriginalFractionsAndExcludeLaterDisk
    CpuTraceBoundary.RetainedQuarticVolumeFailurePublishesNothingAndRecovers
    CpuTraceBoundary.EveryAdvertisedCpuMetricConstructsAndTracesOneRay
    CpuTraceBoundary.FinitePupilOffsetMovesTheLiveCpuLaunchEvent
    CpuTraceBoundary.CancellationDiscardsPrivateRayDataAndAllowsTracerReuse
    CpuTraceBoundary.TruncatedPageThorneLiveProfileUsesDeclaredZeroTorqueEdge
    CpuTraceBoundary.CentralEventIsInvariantUnderBundleFeatureToggle
    CpuTraceBoundary.JacobiBundleTerminatesAtTheSameCausalEvent
    CpuTraceBoundary.OrdinaryEscapeClipsCentralAndJacobiAffineIntervals
    CpuTraceBoundary.OrdinaryEscapeBoundaryLaunchUsesCrossingDirection
    CpuTraceBoundary.OrdinaryEscapeDeclinesExteriorOutwardLaunchWithoutSourceEvent
    CpuTraceBoundary.OrdinaryEscapeExcludesDiskAndVolumeBeyondBoundary
    CpuTraceBoundary.OneSheetEllisNamesTheRegularThroatBoundary
    CpuTraceBoundary.TwoSheetEllisCrossesThroatAndReachesInversionMatchedInfinity
    CpuTraceBoundary.EllisReferenceRetainsExactRadialLengthAndIndependentRefinement
    CpuTraceBoundary.EllisDiagonalAndDenseContractionsAgreeNearCriticalImpact
    CpuTraceBoundary.NonradialEllisFiniteEventsMatchIndependentQuadrature
    CpuTraceBoundary.KottlerReferenceRetainsExactDeSitterAndRadialIdentities
    CpuTraceBoundary.NonradialKottlerFiniteEventsMatchIndependentQuadrature
    CpuTraceBoundary.KottlerBothPastHorizonsRetainRadialAffineOracleAndTracerReuse
    CpuTraceBoundary.SphericalFiniteSkyRotatesWithTheObserver
    CpuTraceBoundary.KottlerOverlapPreservesCoupledSourceMapAgainstNativeChart
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    DNGRParityTest.ExtremalKerrConfiguration
    DNGRParityTest.CameraDistance
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    DeterminismTests.DualArithmeticDeterminism
    DeterminismTests.SchwarzschildMetricDeterminism
    DeterminismTests.KerrMetricDeterminism
    DeterminismTests.ChristoffelDeterminism
    DeterminismTests.GeodesicIntegrationDeterminism
    DeterminismTests.InnerProductDeterminism
    DeterminismTests.NullNormalizationDeterminism
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    DiskAtmosphereTest.ColourCorrectionFollowsThePublishedFit
    DiskAtmosphereTest.DilutionPreservesTheTotalFlux
    DiskAtmosphereTest.LimbDarkeningConservesFluxAndMatchesChandrasekhar
    DiskAtmosphereTest.DisabledAtmosphereIsBitIdentical
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    DiskCoordinateTest.CylindricalHeightAndPolarAngleRoundTripOnTheirOwnedDomain
    DiskCoordinateTest.AxisAndNonFiniteCoordinatesDeclineInsteadOfBecomingEquatorial
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    DiskFootprintTest.NeighbourSpacingBecomesABoxInTheOrbitingFrame
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    DiskSurfaceStructureTest.ZeroAmplitudeReturnsExactlyOne
    DiskSurfaceStructureTest.UnrepresentedInputsDecline
    DiskSurfaceStructureTest.SeedAloneDecidesTheField
    DiskSurfaceStructureTest.EnsembleKeepsMeanFluxAndAmplitude
    DiskSurfaceStructureTest.AzimuthIsPeriodic
    DiskSurfaceStructureTest.PatternOrbitsAtTheKerrRate
    DiskSurfaceStructureTest.WindingStaysBounded
    DiskSurfaceStructureTest.SpiralsTrail
    DiskSurfaceStructureTest.ContinuousAcrossBandsAndGenerations
    DiskSurfaceStructureTest.FootprintRemovesUnresolvedStructure
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    DiskThermodynamicsTest.EfficiencyMatchesKnownBindingEnergies
    DiskThermodynamicsTest.UnrepresentedInputsDecline
    DiskThermodynamicsTest.EddingtonLuminosityMatchesTheStandardValue
    DiskThermodynamicsTest.TemperaturesMatchTheIndependentPageThorneIntegral
    DiskThermodynamicsTest.TemperatureScalesAsRatioOverMassToTheQuarter
    DiskThermodynamicsTest.RadiatedPowerClosesOnTheEddingtonRatio
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    DopriPositionSegment.SamplesTheQuarticAndItsAffineDerivative
    DopriPositionSegment.DegreeEightIsolationCoversEveryRootWithoutGridSampling
    DopriPositionSegment.SameSideQuarticContactsRespectDirectionAndOriginalRestriction
    DopriPositionSegment.TangenciesAndKerrEllipsoidUseTheSameQuartic
    DopriPositionSegment.DiskRootsIncludeTangenciesAndKeepOriginalFractions
    DopriPositionSegment.IncrementBoundarySurvivesLargeOriginsAndInvalidInputsFailClosed
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    DualNumberTests.AdditiveIdentity
    DualNumberTests.MultiplicativeIdentity
    DualNumberTests.AdditiveInverse
    DualNumberTests.AdditionCommutativity
    DualNumberTests.MultiplicationCommutativity
    DualNumberTests.AdditionAssociativity
    DualNumberTests.Distributivity
    DualNumberTests.Nilpotency
    DualNumberTests.ProductFormula
    DualNumberTests.DivisionFormula
    DualNumberTests.SinDerivative
    DualNumberTests.SinDerivativeMultipleAngles
    DualNumberTests.CosDerivative
    DualNumberTests.SqrtDerivative
    DualNumberTests.SqrtDerivativeMultiplePoints
    DualNumberTests.ChainRuleSinSquare
    DualNumberTests.ChainRuleSqrtSin
    DualNumberTests.ScalarMultiplication
    DualNumberTests.ScalarDivision
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    Error.ExpectedPropagatesValue
    Error.FailCarriesDomainOperationAndDetail
    Error.DescriptionNamesDomainOperationAndDetail
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    FisheyeCameraTest.CentreRayPointsInward
    FisheyeCameraTest.EdgeRayPerpendicularAt180Fov
    FisheyeCameraTest.ProjectionMaskedRayIsInactiveAndRepresented
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    FullPathAcceptance.CpuChargedFiniteEventsMapsAndRefinement
    FullPathAcceptance.CpuIndependentCarterEventsMapsAndRefinement
    FullPathAcceptance.VulkanRetainedIndependentCarterEventsMapsAndRefinement
    FullPathAcceptance.VulkanRetainedNearExtremalRayConservesIndependentInvariants
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    GeodesicPathTests.PhotonSphereInstability
    GeodesicPathTests.WeakFieldLightDeflection
    GeodesicPathTests.RadialInfallApproachesHorizon
    GeodesicPathTests.KerrFrameDragging
    GeodesicPathTests.PhiWrapContinuity
    GeodesicPathTests.MetricSignatureCorrect
    GeodesicPathTests.KerrMetricSignature
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    GeodesicStateDTests.DefaultConstruction
    GeodesicStateDTests.ConstructionFromPosAndMom
    GeodesicStateDTests.ConservedQuantitiesSchwarzschildLike
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    GeodesicTests.FlatSpaceZeroAcceleration
    GeodesicTests.NormalizeNullPreservesCondition
    GeodesicTests.RadialNullVectorSatisfiesSchwarzschildForm
    GeodesicTests.TimelikeVectorNormalization
    GeodesicTests.LorentzBoostedObserver
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    HamiltonianStateDTests.DefaultConstruction
    HamiltonianStateDTests.RoundTripViaGeodesicState
    HamiltonianStateDTests.ConstructFromGeodesicState
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    HorizonAuthority.TinyChargeAtEqualMassAndSpinIsExactlySuperextremal
    HorizonAuthority.RoundedPythagoreanEqualityDoesNotDefineExtremality
    HorizonAuthority.NearExtremalFloatSpinKeepsDistinctFiniteRoots
    HorizonAuthority.ScalingAvoidsOverflowAndUnderflowOfSquaredParameters
    HorizonAuthority.SmallPositiveInnerRootSurvivesCancellation
    HorizonAuthority.UnrepresentableRootPairDoesNotSelectHorizonFreeRoute
    HorizonAuthority.SchwarzschildNativeAndKottlerContractsRemain
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ICameraTest.GetPositionReturnsConfigCoordinates
    ICameraTest.SetConfigUpdatesRayGeneration
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    KernelInfinityDevice.Fp32IndependentDirectionsVariationsAndTerminalStates
    KernelInfinityDevice.CompensatedIndependentDirectionsVariationsAndTerminalStates
    KernelInfinityDevice.Fp64IndependentDirectionsVariationsAndTerminalStates
    KernelInfinityDevice.FinishDeclinesWithoutPublishingPartialResults
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    KernelParity.CameraFramePreservesActivePrecisionFp32
    KernelParity.CameraFramePreservesActivePrecisionCompensatedFp32
    KernelParity.CameraFramePreservesActivePrecisionFp64
    KernelParity.MetricConnectionAndJetShareRepresentedParametersFp32
    KernelParity.MetricConnectionAndJetShareRepresentedParametersCompensatedFp32
    KernelParity.MetricConnectionAndJetShareRepresentedParametersFp64
    KernelParity.ThinLensPupilProjectionAndFocusMatchIndependentCoreModel
    KernelParity.KerrSchildMetricMatchesLegacyToOnePartInMillion
    KernelParity.RepresentedSubThresholdKerrMetricIsScaleCovariant
    KernelParity.UnrepresentedKerrStageShrinksBeforeMetricEvaluation
    KernelParity.RejectedNeighbourRetriesExactMinimumFp32
    KernelParity.RejectedNeighbourRetriesExactMinimumFp32Comp
    KernelParity.RejectedNeighbourRetriesExactMinimumFp64
    KernelParity.CapturedKerrFloorCompositeMatchesCanonicalEndpointFp32
    KernelParity.CapturedKerrFloorCompositeMatchesCanonicalEndpointFp32Comp
    KernelParity.NullProjectionPreservesConeBranchAndFailsClosed
    KernelParity.WormholeAndWarpMetricMatchLegacy
    KernelParity.IsotropicEllisMetricAndConnectionMatchCoreOnBothSheets
    KernelParity.UnnormalisedOrNonEllisDeviceProfilesFailClosed
    KernelParity.UnresolvedWarpProfilesFailClosedOnDevice
    KernelParity.SphericalCaptureEventFindsHiddenAndTangentContacts
    KernelParity.ActualAffineAndJacobiClocksMatchFp32
    KernelParity.ActualAffineAndJacobiClocksMatchFp32Comp
    KernelParity.ActualAffineAndJacobiClocksMatchFp64
    KernelParity.FiniteEscapeUsesFirstOutwardEventAndClippedIntervalAcrossRungs
    KernelParity.EllisTwoSheetTraceCrossesThroatAndMapsTheOppositeSky
    KernelParity.KerrSchildChristoffelMatchesLegacyToOnePartInMillion
    KernelParity.FullPageThorneDiskTemperatureMatchesIndependentCoreModel
    KernelParity.PageThorneNearBothSpinLimitsAndTruncatedEdges
    KernelParity.RepresentedSmallKerrSpinDoesNotAliasToSchwarzschildIsco
    KernelParity.ShakuraSunyaevZeroTorqueTemperatureMatchesCoreModel
    KernelParity.TruncatedGaussianOpacityMatchesFiniteColumnCoreClosure
    KernelParity.OpticallyThinGreyLayerAbsorptionMatchesHostAuthority
    KernelParity.ArbitraryLatitudeKerrZamoMatchesHostAuthority
    KernelParity.EquatorialKerrDiskTransferMatchesHostAuthority
    KernelParity.BlackbodyMatchesIntegratedCoreSpectrum
    KernelParity.XyzD65ToLinearSrgbMatchesHostAuthority
    KernelParity.Cie1931TwoDegreeFitMatchesHostAuthority
    KernelParity.DiskEmissionAppliesExactlyOneGFourthFactor
    KernelParity.DiskRadianceMatchesIndependentVisibleBandInEveryPrecision
    KernelParity.NearExtremalKerrLiveRenderIntegratorConservesEnergyAngularMomentumAndCarter
    KernelParity.PrecisionProbeArtifactsCarryOnlyTheirDeclaredFloat64Capability
    KernelParity.PrecisionRungsConserveNearExtremalKerrWithoutImageComparison
    KernelParity.BeamEllipseRetainsBothAxesAndOutputOrientation
    KernelParity.PointStarAngularWeightMatchesIndependentOracle
    KernelParity.CelestialTangentBasisIsSharedByBeamAndPointFilter
    KernelParity.GeodesicDeviationIsFiniteAndCurvedNearBlackHole
    KernelParity.DeviceTidalContractionMatchesAnalyticSchwarzschildAtMatchedEvents
    KernelParity.DeviceTidalContractionMatchesAnalyticKerrAtMatchedEvents
    KernelParity.DeviceRadialPointSourceCongruenceMatchesClosedForm
    KernelParity.FourColumnRK4MapMatchesIndependentNeighboursFp64
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    KernelPortability.CudaEmissionCarriesTheNativeComputeEntryPoint
    KernelPortability.MetalEmissionCarriesTheNativeComputeEntryPoint
    PROPERTIES LABELS "Mandatory;Operational"
)

set_tests_properties(
    KerrFiniteImage.DiskReachingNearlyToTheSkyIsHitWhereItIsCrossed
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    KerrInfinity.IntervalWideningPreservesBinary64Bounds
    KerrInfinity.FlatOblateRaysAndAxesReachExactCartesianSky
    KerrInfinity.VaryingHandoffAndTangentMatchExactFlatDerivative
    KerrInfinity.FrequencyScaleAndSignedParityArePreserved
    KerrInfinity.AxisPrincipalRaysHaveAnalyticAngularVariation
    KerrInfinity.KerrTailMatchesIndependentSeparatedReference
    KerrInfinity.RadialTurnMatchesIndependentMinoTimeScatteringAndColumns
    KerrInfinity.RadialTurnDeclinesCaptureAndUnresolvedTurns
    KerrInfinity.RejectsHiddenRadialTurningPoint
    KerrInfinity.MassSpinAndRadiusScalingPreserveDirectionAndJacobian
    KerrInfinity.NearCriticalSchwarzschildDerivativeMatchesIndependentRadialIntegral
    KerrInfinity.ExteriorTurnReachesWorkLimitOnAWorkerStack
    KerrInfinity.RejectsUnrepresentedInputsAndWorkExhaustion
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    KerrMetricDTest.MetricInverseIdentity_Schwarzschild
    KerrMetricDTest.MetricInverseIdentity_Kerr
    KerrMetricDTest.ChristoffelSymmetry
    KerrMetricDTest.HamiltonianNullGeodesic
    KerrMetricDTest.HorizonRadius
    KerrMetricDTest.ExactExtremalParametersAreNotSilentlyRewritten
    KerrMetricDTest.BoyerLindquistAxisAndNonFinitePhaseSpaceDeclineWithoutClamping
    KerrMetricDTest.ISCORadius
    KerrMetricDTest.PhotonSphereRadius
    KerrMetricDTest.ChristoffelMatchesFiniteDifferencesOfMetric
    KerrMetricDTest.SecondDerivativesMatchFiniteDifference
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    KerrOrbitAuthority.EveryCpuConsumerSharesSignedIscoAndCircularEmitterLaw
    KerrOrbitAuthority.UnrepresentedInputsDeclineInsteadOfChangingTheOrbit
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    KerrSchildFieldEquations.LiveCartesianFamilySatisfiesEinsteinMaxwell
    KerrSchildFieldEquations.KerrNewmanPotentialIsSourceFreeOutsideTheRing
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    KerrSchildSkyAxes.AreOrthonormalAndSymmetricInBothCharts
    KerrSchildSkyAxes.DirectionsRotateWithTheMetricIsometries
    KerrSchildSkyAxes.FlatAndZeroSpinLimitsAreContinuous
    KerrSchildSkyAxes.DirectionDerivativeMatchesClosedFormDifferences
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    KerrTests.MetricMatchesIndependentCartesianKerrSchildForm
    KerrTests.ComputedRadiusSatisfiesTheDefiningOblateQuartic
    KerrTests.CartesianMetricIsScaleCovariantBelowTheFormerSpinFloor
    KerrTests.SingularKerrDiskDeclinesInsteadOfReceivingAnEpsilonRadius
    KerrTests.HorizonsAndCaptureFollowTheIndependentKerrPolynomial
    KerrTests.ExactExtremalIscoIsNotClampedAndUndefinedDomainsDecline
    KerrTests.StaticLimitAuthorityIsAZeroOfProductionGtt
    KerrTests.ZeroSpinEqualsProductionSchwarzschild
    KerrTests.ClosedFormInverseMultipliesToIdentity
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    KerrZamoTransfer.ArbitraryLatitudeMatchesIndependentBoyerLindquistContraction
    KerrZamoTransfer.KerrSchildSlicingNormalIsNotTheOffEquatorialZamo
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    KottlerHorizonTests.ExactRootsSeparateBlackHoleCaptureFromCosmologicalHorizon
    KottlerHorizonTests.PureDeSitterHasOnlyACosmologicalHorizon
    KottlerHorizonTests.RegularDeSitterOriginUsesTheExactAnalyticLimit
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    LivePathConservationTests.SchwarzschildEnergyAndAngularMomentum
    LivePathConservationTests.KerrEnergyAndAngularMomentum
    LivePathConservationTests.NearExtremalKerrEnergyAngularMomentumAndCarter
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    MandatoryKillingTests.SchwarzschildEnergyConservation
    MandatoryKillingTests.SchwarzschildAngularMomentumConservation
    MandatoryKillingTests.KerrEnergyConservation
    MandatoryKillingTests.KerrAngularMomentumConservation
    MandatoryKillingTests.ReissnerNordstromEnergyConservation
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    Mat4dTest.Identity
    Mat4dTest.MatrixVectorMultiply
    Mat4dTest.Determinant
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    Mat4dTests.DefaultIsZero
    Mat4dTests.IdentityDiagonal
    Mat4dTests.Trace
    Mat4dTests.IdentityDeterminant
    Mat4dTests.ZeroDeterminant
    Mat4dTests.KnownDeterminant
    Mat4dTests.MatrixVectorMultiplication
    Mat4dTests.ScalarMultiplication
    Mat4dTests.Addition
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    MetricDerivativeHessian.AnalyticKerrFamilyMatchesIndependentFourthOrderMetricStencil
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    MetricDerivativeTests.KerrSchildDerivativeSymmetry
    MetricDerivativeTests.KerrSchildFiniteDifferenceAgreement
    MetricDerivativeTests.KerrSchildNonZeroDerivatives
    MetricDerivativeTests.EllisDrainholeDerivativeSymmetry
    MetricDerivativeTests.EllisDrainholeRadialDerivative
    MetricDerivativeTests.EllisDrainholeAngularDerivative
    MetricDerivativeTests.EllisDrainholeFiniteDifferenceAgreement
    MetricDerivativeTests.AlcubierreDerivativeSymmetry
    MetricDerivativeTests.AlcubierreTimeDerivative
    MetricDerivativeTests.AlcubirrreFiniteDifferenceAgreement
    MetricDerivativeTests.AlcubierreOutsideBubble
    MetricDerivativeTests.ChristoffelSymmetryFromDerivatives
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    MetricLoaderChainTests.AllMetricsHaveName
    MetricLoaderChainTests.AllMetricsHaveParameters
    MetricLoaderChainTests.AllMetricsEvaluateAtStandardPosition
    MetricLoaderChainTests.AllMetricsHaveLorentzianSignature
    MetricLoaderChainTests.AllMetricsAreSymmetric
    MetricLoaderChainTests.SchwarzschildMassParameterWorks
    MetricLoaderChainTests.KerrSpinParameterWorks
    MetricLoaderChainTests.RNChargeParameterWorks
    MetricLoaderChainTests.KerrReducesToSchwarzschild
    MetricLoaderChainTests.RNReducesToSchwarzschild
    MetricLoaderChainTests.FarFieldAsymptoticFlatness
    MetricLoaderChainTests.MinkowskiIsExactlyFlat
    MetricLoaderChainTests.HandlesNearPoles
    MetricLoaderChainTests.HandlesNearHorizon
    MetricLoaderChainTests.MetricDerivativesFinite
    MetricLoaderChainTests.MinkowskiZeroDerivatives
    MetricLoaderChainTests.SequentialEvaluationsStable
    MetricLoaderChainTests.DifferentPositionsDifferentMetrics
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    MetricRegistryTests.EveryCanonicalNameParsesToItsOwnId
    MetricRegistryTests.EveryAliasParsesToItsOwnId
    MetricRegistryTests.ParsingIsCaseInsensitive
    MetricRegistryTests.UnknownNamesFailInsteadOfDefaulting
    MetricRegistryTests.MetricInfoRoundTripsById
    MetricRegistryTests.PositiveLambdaObserverAndHorizonShareOneCausalDomain
    MetricRegistryTests.KnownMetricNamesListsEveryCanonicalName
    MetricRegistryTests.FamilyDisplayNamesRoundTrip
    MetricRegistryTests.BackendSupportMatchesImplementations
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    MetricValidationTests.KerrSchild_MetricSymmetry
    MetricValidationTests.KerrSchild_LorentzianSignature
    MetricValidationTests.KerrSchild_NoNaNInf
    MetricValidationTests.KerrSchild_MinkowskiLimit
    MetricValidationTests.KerrSchild_SchwarzschildWeakField
    MetricValidationTests.KerrMetricD_MetricSymmetry
    MetricValidationTests.KerrMetricD_InverseAccuracy
    MetricValidationTests.KerrMetricD_ChristoffelSymmetry
    MetricValidationTests.KerrMetricD_RiemannAntisymmetry
    MetricValidationTests.KerrMetricD_KretschmannScalar
    MetricValidationTests.KerrMetricD_RiemannMatchesFiniteDifferenceChristoffel
    MetricValidationTests.KerrMetricD_RiemannVacuumRicci
    MetricValidationTests.KerrMetricD_RiemannLoweredSymmetries
    MetricValidationTests.KerrMetricD_KretschmannMatchesRiemannContraction
    MetricValidationTests.KerrMetricD_HorizonRadius
    MetricValidationTests.KerrMetricD_ISCORadius
    MetricValidationTests.KerrMetricD_NoNaNInf
    MetricValidationTests.MorrisThorne_MetricSymmetry
    MetricValidationTests.MorrisThorne_FlareOutCondition
    MetricValidationTests.MorrisThorne_ThroatCondition
    MetricValidationTests.MorrisThorne_NoNaNInf
    MetricValidationTests.MorrisThorne_LorentzianSignature
    MetricValidationTests.SchwarzschildConsistency
    MetricValidationTests.KerrMetricD_DeterminantNonZero
    MetricValidationTests.KerrMetricD_NearHorizonStability
    MetricValidationTests.KerrMetricD_NearPoleStability
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    MorrisThorneCartesianTests.ChartAgreementWithSphericalFamily
    MorrisThorneCartesianTests.DerivativesMatchFiniteDifferencesOfMetric
    MorrisThorneCartesianTests.RetainedDiagonalMatchesEveryPublicComponentOnBothSheets
    MorrisThorneCartesianTests.AnalyticInverseIsExact
    MorrisThorneCartesianTests.CurvatureAndRadialNullEnergyConditionMatchExactEllis
    MorrisThorneCartesianTests.ThroatIsARegularTopologyBoundaryNotACaptureSurface
    MorrisThorneCartesianTests.InversionExchangesEndsAndPreservesArealRadius
    MorrisThorneCartesianTests.SecondSheetSkyUsesTheExactInversionJacobian
    MorrisThorneCartesianTests.ThroatAndPositiveRadiusSecondSheetAreFiniteAndUnclamped
    MorrisThorneCartesianTests.SphericalArealChartDeclinesItsCoordinateSingularities
    MorrisThorneCartesianTests.AcceptedSegmentFindsHiddenAndTangentThroatContacts
    MorrisThorneCartesianTests.DirectionalBoundaryIgnoresTangentAndSelectsInwardCrossing
    MorrisThorneCartesianTests.NonEllisCartesianRequestsFailClosed
    MorrisThorneCartesianTests.LiveEllisRejectsUnnormalisedLapseAndIrrelevantShapeData
    MorrisThorneCartesianTests.ParameterBoundsMatchConfigAuthority
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    MuellerMatrixTests.IdentityPreservesStokes
    MuellerMatrixTests.HorizontalPolariserOnUnpolarised
    MuellerMatrixTests.VerticalPolariserOnUnpolarised
    MuellerMatrixTests.CrossedPolariersExtinguish
    MuellerMatrixTests.QuarterWavePlateConvertsToCircular
    MuellerMatrixTests.CompositionAssociativity
    MuellerMatrixTests.DepolariserReducesPolarisation
    MuellerMatrixTests.HalfWavePlateFlipsHandedness
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    NaNInfDetectionTests.DualDivisionByZero
    NaNInfDetectionTests.DualSqrtNegative
    NaNInfDetectionTests.DualLogNonPositive
    NaNInfDetectionTests.DualSqrtNearZeroDerivative
    NaNInfDetectionTests.SchwarzschildMetricFinite
    NaNInfDetectionTests.SchwarzschildNearHorizon
    NaNInfDetectionTests.KerrMetricFinite
    NaNInfDetectionTests.KerrNearPoles
    NaNInfDetectionTests.TensorOperationsFinite
    NaNInfDetectionTests.ChristoffelFinite
    NaNInfDetectionTests.LargeValuesDoNotOverflow
    NaNInfDetectionTests.SmallValuesDoNotUnderflow
    PROPERTIES LABELS "Mandatory;Stability"
)

set_tests_properties(
    NumericalStabilityTest.NoNaNInMetric
    NumericalStabilityTest.DeterministicIntegration
    PROPERTIES LABELS "Mandatory;Stability"
)

set_tests_properties(
    NumericalStabilityTests.DualZeroHandling
    NumericalStabilityTests.DualDivisionSmallDenominator
    NumericalStabilityTests.SqrtNearZero
    NumericalStabilityTests.TrigLargeAngles
    NumericalStabilityTests.VectorSmallMagnitude
    NumericalStabilityTests.VectorLargeComponents
    NumericalStabilityTests.InnerProductNearNull
    NumericalStabilityTests.ChristoffelNearSingular
    PROPERTIES LABELS "Mandatory;Stability"
)

set_tests_properties(
    ObjectFrame.CentreFollowsTheGeodesicAndAxesMeasureItsRestSpace
    ObjectFrame.NormalCoordinatesLeaveOnlyCurvatureInTheRestMetric
    ObjectFrame.RadialLinesKeepTheirBoyerLindquistProperLength
    ObjectFrame.EnclosesTheSurfaceInItsStatedBounds
    ObjectFrame.RejectsBodiesItCannotRepresentWithAReason
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ObjectHit.MatchesIndependentIntegrationInEveryImageOrder
    ObjectHit.RadialLightTravelTimeHasTheClosedForm
    ObjectHit.ApproachesAMovingSphereInFlatSpace
    ObjectHit.AxisCameraSeesTheClosedFormFrequencyRatio
    ObjectHit.ContactIsIndependentOfTheStepSize
    ObjectHit.GrazingDecisionFollowsTheTrueClosestApproach
    ObjectHit.EarlyCaptureKeepsABodyInsideTheDiskHole
    ObjectHit.NearestOfBodiesAndDiskEndsTheRay
    ObjectHit.VolumeIsVisitedOnlyUpToTheBody
    ObjectHit.DeclinesStateTheirReason
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ObjectScale.ConvertsStatedUnits
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ObjectSurface.LongitudeStartsAtTheHoleAndRunsEast
    ObjectSurface.EastwardRotationMovesTheHoleWestInProperTime
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ObjectTides.TideFactorMatchesTheConservedQuantitiesOfTheOrbit
    ObjectTides.FarLimitsAreTheNewtonianOnes
    ObjectTides.EarthNumbersSeparateTheThreeOutcomes
    ObjectTides.ExaggeratedBodiesWarnWithoutChangingTheScene
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ObserverFrameTests.MovingKerrSchildObserverProducesAnOrthonormalTetrad
    ObserverFrameTests.InvalidWorldlineCannotBecomeASilentStaticObserver
    ObserverFrameTests.MovingCameraLaunchMatchesIndependentLorentzTransform
    ObserverFrameTests.KerrCameraRayIsPastNullAndLaunchFrequencyIsOne
    ObserverFrameTests.EulerianReferenceRemainsTimelikeInsideTheKerrErgosphere
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    OracleConnection.AnalyticConnectionAgreesWithMetricDerivatives
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ParallelTransportTests.ApplyPreservesIntensity
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    PinholeCameraTest.CentreRayPointsInward
    PinholeCameraTest.RayDirectionIsNormalised
    PinholeCameraTest.OriginMatchesConfig
    PinholeCameraTest.RightPixelIncreasesAzimuth
    PinholeCameraTest.UpPixelDecreasesTheta
    PinholeCameraTest.RayIsActiveAndRepresented
    PinholeCameraTest.TimeComponentIsZero
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    PlatformPaths.PlatformNameIsNonEmpty
    PlatformPaths.ConfigSearchPathsAreOrderedAndNonEmpty
    PlatformPaths.AbsentResourceResolvesToNullopt
    PlatformPaths.ExecutableDirectoryIsResolved
    PlatformPaths.ExplicitResourceRootDisablesFallbacks
    PlatformPaths.ResourceNamesAndSymlinksCannotEscapeTheSelectedVolume
    PROPERTIES LABELS "Mandatory;Operational"
)

set_tests_properties(
    PointSourceResponseTest.TracedImageDensityKeepsTheOriginalGaussianAndSignedMeasure
    PointSourceResponseTest.IntegratedDetectorFluxFollowsSignedAffineLensMeasure
    PointSourceResponseTest.UnresolvedImageShapeStaysInDetectorCoordinates
    PointSourceResponseTest.EllipticalSupportRejectsInsideMajorCircleOutsideEllipse
    PointSourceResponseTest.SingularAndBroadMapsRequestRefinementWithoutFloors
    PointSourceResponseTest.InvalidArithmeticIsDistinctFromEmptyContribution
    PointSourceResponseTest.CatalogueAccumulationPreservesFluxColorAndExactSupport
    PointSourceResponseTest.CatalogueBandTransferComposesDensityAndMovingFrequency
    PointSourceResponseTest.CatalogueBandTransferKeepsFluxAndDensityLinear
    PointSourceResponseTest.CatalogueBandTransferDeclinesInvalidFrequencyAndPartialFailure
    PointSourceResponseTest.CompositionCancellationAndUnrepresentedParityDecline
    PointSourceResponseTest.MovingThinLensAndSourceMapComposeIntoReceivedFlux
    PointSourceResponseTest.RestrictedCellsPreserveOriginalGaussianAndNormalization
    PointSourceResponseTest.RestrictedCellsOwnSharedEdgesAndKeepParentCutoff
    PointSourceResponseTest.RestrictedCellsDeclineInvalidOrUnrepresentedGeometry
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    PointSourceTransfer.ReferenceFrequencyPreservesCatalogueColourAndFlux
    PointSourceTransfer.ShiftedSpectrumMatchesIndependentFixedBandPlanckLaw
    PointSourceTransfer.RejectsReciprocalExtraGainAndShiftedNormalizerSubstitutions
    PointSourceTransfer.MovingObserverUsesBandGainAndAngularAreaExactlyOnce
    PointSourceTransfer.ShiftedTemperatureHasNoCatalogueLookupClamp
    PointSourceTransfer.InvalidOrOverflowingTransferHasNoPublishedValue
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    PolarisationAcceptance.NormalEmissionHasFiniteUnpolarisedStokes
    PolarisationAcceptance.ActualDiskStokesMatchWalkerPenroseReconstruction
    PolarisationAcceptance.CommittedOutwardTransportReachesPhysicalEscapeAndObserverIsPassive
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    PolarisedEmissionTests.ChandrasekharAtmosphereHasPhysicalEndpointPolarisation
    PolarisedEmissionTests.ChandrasekharAtmospherePreservesHemisphericFlux
    PolarisedEmissionTests.ChandrasekharAtmosphereRejectsInvalidDirectionCosines
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    PortableBinary32.MatchesIndependentExactCorpus
    PROPERTIES LABELS "Mandatory;Stability"
)

set_tests_properties(
    RK45IntegratorTests.DefaultConfigReasonable
    RK45IntegratorTests.OptimalStepIncreasesForSmallError
    RK45IntegratorTests.OptimalStepDecreasesForLargeError
    RK45IntegratorTests.OptimalStepRespectsBounds
    RK45IntegratorTests.AcceptedDenseErrorOnlyLimitsGrowth
    RK45IntegratorTests.MinkowskiStraightLine
    RK45IntegratorTests.MinkowskiNullConstraint
    RK45IntegratorTests.SchwarzschildIntegration
    RK45IntegratorTests.SchwarzschildNullConstraint
    RK45IntegratorTests.StepAdaptsToCurvature
    RK45IntegratorTests.RK45MatchesRK4Approximately
    RK45IntegratorTests.StepRejectionWorks
    RK45IntegratorTests.UnrepresentedStageShrinksBeforeMetricEvaluation
    RK45IntegratorTests.RejectionMaySelectTheMinimumStepBeforeTerminating
    RK45IntegratorTests.DoublePrecisionStagesMatchAnAnalyticRindlerNullRay
    RK45IntegratorTests.OutgoingChartPreservesMetricKillingQuantitiesAndInverseMap
    RK45IntegratorTests.AcceptedEndpointsReuseOwnedGeometryAndPreserveAccelerationWords
    RK45IntegratorTests.NullDefectAboveTheDeclaredBoundIsRejectedBeforeProjection
    RK45IntegratorTests.NullProjectionPreservesTheIncomingLightConeBranch
    RK45IntegratorTests.NoNaNInResults
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ReissnerNordstromTests.MetricMatchesIndependentCartesianKerrSchildForm
    ReissnerNordstromTests.AnalyticDerivativesMatchIndependentFiniteDifferences
    ReissnerNordstromTests.ZeroChargeEqualsProductionSchwarzschild
    ReissnerNordstromTests.HorizonAuthoritiesSatisfyTheIndependentPolynomial
    ReissnerNordstromTests.SuperExtremalDomainHasNoHorizonOrCaptureSurface
    ReissnerNordstromTests.ClosedFormInverseMultipliesToIdentity
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    RenderCommandParse.UsageNamesTheFitWithoutAdvertisingAnAcesTransform
    RenderCommandParse.UsageDeclaresTemporalTransferFailClosed
    RenderCommandParse.SkyFileReachesTheSessionAndExcludesPointStars
    RenderCommandParse.BasicFlagsMapToConfig
    RenderCommandParse.RepresentedVolumetricAndFilmFlagsSetEnables
    RenderCommandParse.FeatureParametersSelectTheirOwningModels
    RenderCommandParse.MotionBlurAndWormholeTopologyReachTheValidatedSchema
    RenderCommandParse.ExoticMetricScalesReachTheValidatedSchema
    RenderCommandParse.UnknownMetricFailsValidation
    RenderCommandParse.UnknownOptionRejected
    RenderCommandParse.MissingOutputDirectoryDeclinesBeforeRendering
    RenderCommandParse.TrailingNumericGarbageRejected
    RenderCommandParse.NonFiniteNumericValueRejected
    RenderCommandParse.UnexpectedPositionalArgumentRejected
    RenderCommandParse.MetricOverrideDefaultsMassWithoutDiscardingExplicitInput
    RenderCommandParse.BareMetricSelectionGivesAValidConfiguration
    RenderCommandParse.MetricDefaultsDoNotReplaceExplicitDiskOrLambda
    RenderCommandParse.SpinAloneSelectsKerrAndRetrogradeNegatesIt
    RenderCommandParse.QualityPresetsYieldToExplicitOptionsInAnyOrder
    RenderCommandParse.CinematicKeepsExplicitValuesInAnyOrder
    RenderCommandParse.IntegerOptionsRejectFractionsAndBooleans
    RenderCommandParse.AdmissionDemandFollowsTheResolvedSession
    RenderCommandParse.RetiredBackendNamesAreNotRemapped
    RenderCommandParse.MalformedCameraBetaRejected
    PROPERTIES LABELS "Mandatory;Operational"
)

set_tests_properties(
    RenderPipelineTests.LightrayInitialization
    RenderPipelineTests.LightrayPositionFinite
    RenderPipelineTests.AccelerationIsFinite
    RenderPipelineTests.SchwarzschildAccelerationNearHorizon
    RenderPipelineTests.IntegrateStepProducesValidState
    RenderPipelineTests.MultipleStepsProgressRay
    RenderPipelineTests.RK45StepSucceeds
    RenderPipelineTests.RK45ProducesFiniteValues
    RenderPipelineTests.DifferentMetricsGiveDifferentPaths
    RenderPipelineTests.HandlesNearPoleTheta
    RenderPipelineTests.HandlesLargeRadius
    RenderPipelineTests.IntegrationIsDeterministic
    RenderPipelineTests.KerrFrameDragging
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    RenderSessionProbe.TraceDomainScalesWithMassAndEnclosesTheObserver
    RenderSessionProbe.GeometricMetadataNeverInventsPhysicalLengthUnits
    RenderSessionProbe.DiskExtentRoundTripsAndRequiresAnEnabledSupportedAnnulus
    RenderSessionProbe.FeatureSpecificControlsRequireOwnersAtTypedBoundary
    RenderSessionProbe.LowLevelTracerRejectsUnownedOrPartialFeatureControls
    RenderSessionProbe.FilmFinishPresetsRetainUnspecifiedPresetControls
    RenderSessionProbe.LiftedShadowsPresetIsAcceptedAndProjected
    RenderSessionProbe.BackendAutoResolvesByDeviceRegistryAndCapabilities
    RenderSessionProbe.FastCpuImagePathFollowsTheSeparatedSkyConditions
    RenderSessionProbe.BackendAutoPreservesStrictDeviceAndPrecisionRequests
    RenderSessionProbe.BackendAutoUsesCpuWithNoIcdAndKeepsExplicitVulkanIntent
    RenderSessionProbe.ConfigurationConversionPreservesObserverAndDiskControls
    RenderSessionProbe.BolometricDiskLookIsSelectedOnlyByName
    RenderSessionProbe.InMemoryPreviewRejectsInactiveOutputPath
    PROPERTIES LABELS "Mandatory;Operational"
)

set_tests_properties(
    RetainedArithmetic.SmallTermsSurviveLargeSumsProductsAndDivision
    RetainedArithmetic.ProductsCrossGuardedScaleWithoutDroppingLimbs
    RetainedArithmetic.FourVariationLanesKeepScalarLimbsAndExceptionalProducts
    RetainedArithmetic.CartesianGradientMatchesIndependentRationalValues
    RetainedArithmetic.BothChartsPublishTheSameRoundedAndRetainedGeometry
    RetainedArithmetic.CompleteCriticalMetricMatchesIndependentPrecisionWitnesses
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    RetainedCameraProgram.Fp32CompletePhysicalLaunchAndRefusals
    RetainedCameraProgram.CompensatedCompletePhysicalLaunchAndRefusals
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    RetainedComputeAdmission.ArithmeticRefusalPrecedesKernelLoading
    RetainedComputeAdmission.StageSevenGrantsPreservePayloadAndConsumeTokens
    RetainedComputeAdmission.StageSevenFailureCannotPublishPartialOrOldIssuance
    RetainedComputeAdmission.StageSevenRequestKeepsStockUnsupportedArithmetic
    RetainedComputeAdmission.FmaSelectsOnlyNativeWideProductsAndPreservesAllocation
    RetainedComputeAdmission.CameraCancellationPrecedesNumericalRefusal
    RetainedComputeAdmission.SafetyLimitJudgesDeviceTimeAndCountsHostStalls
    RetainedComputeAdmission.SoftwareRendererPreparationPreservesPhysicalAccounting
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    RetainedComputeTest.BatchedCameraPreservesPhysicalColumnsAndRejectsInvalidRows
    RetainedComputeTest.SoftwareRendererPreparationPreservesBuffersAndPhysicalFeedback
    RetainedComputeTest.SmoothRayCameraPreservesPhysicalLensDerivatives
    RetainedComputeTest.JointRkStagesRetainCriticalIncrementsAndEmbeddedError
    RetainedComputeTest.SchwarzschildStagesPreserveIndependentFieldsAndGeneralFallback
    RetainedComputeTest.MixedIndependentTransportLayersPreserveWordsAndRefusal
    RetainedComputeTest.FactoredEndpointsPreserveIndependentRootsAndBoundaryAdmission
    RetainedComputeTest.ProjectedEndpointsKeepPhysicalColumnsAndRetainedContinuation
    RetainedComputeTest.DenseSegmentsPreserveSmallCovariantArrivalDerivatives
    RetainedComputeTest.ZeroFractionArrivalsPreserveProgramAuthorityAndCompleteRefusal
    RetainedComputeTest.PhysicalInitializationRetainsTheHamiltonianResidual
    RetainedComputeTest.DeviceTimestampsPreserveOriginalIntervalResults
    RetainedComputeTest.WideDeviceTimestampsPreserveOriginalIntervalResults
    RetainedComputeTest.CoupledIntervalsRequireEmbeddedAndIndependentDenseAgreement
    RetainedComputeTest.SharedEndpointDensePreservesPrivateIntervalsAndSerialRetry
    RetainedComputeTest.ProjectionReserveKeepsLogicalCohortsBounded
    RetainedComputeTest.SharedTracerCompletesDeviceIntervalsAndRetainsRollbackState
    RetainedComputeTest.RejectedStepRowsCannotExposeOldOrPartialCandidates
    RetainedComputeTest.Fp64ProductsPreserveIndependentScienceOrDeclineUnsupportedDevices
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    RetainedDopriTest.IndependentQuarticPreservesCompletePhase
    RetainedDopriTest.MalformedRowsRefuseAndRecover
    RetainedDopriTest.CurvedTransportConnectsSamplerAndProjection
    RetainedDopriTest.ConnectedIntervalsPreserveTrialsAndIndependentBudgets
    RetainedDopriTest.SamplerPreservesPhysicalArrivalAndRejectsInconsistentRates
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    RetainedValue.RepresentationMatchesTheLibraryDefinition
    RetainedValue.Binary64InputsKeepTheirRepresentationResidual
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    SceneFile.MinimalSceneIsTheVersionOneDefaults
    SceneFile.ErrorsNameTheFieldTheProblemAndAnExample
    SceneFile.CommentsAreAccepted
    SceneFile.PathsStayInsideAllowedFolders
    SceneFile.SkyFileIsRelativeToTheSceneAndSurvivesConversion
    SceneFile.FrameRateDoesNotChangeTheSceneClock
    SceneFile.RealTimeUsesTheSolarMass
    SceneFile.StillWithRingsBecomesOneFrame
    SceneFile.ApplyingKeepsMachineSettings
    SceneFile.ConversionExpressesLengthsInM
    SceneFile.ConvertedSequencesSampleTheSameFrames
    SceneFile.ShippedExamplesLoad
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    SchwarzschildTests.MetricMatchesIndependentCartesianKerrSchildForm
    SchwarzschildTests.AnalyticDerivativesMatchIndependentFiniteDifferences
    SchwarzschildTests.HorizonAndCaptureUseTheExactArealRadius
    SchwarzschildTests.FarFieldPerturbationHasExactInverseRadiusScaling
    SchwarzschildTests.StationaryClockRateMatchesTheExactStaticPotential
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    Sha256Tests.EmptyStringMatchesNistKnownAnswer
    Sha256Tests.AbcMatchesNistKnownAnswer
    Sha256Tests.MultiBlockPaddingMatchesNistKnownAnswer
    Sha256Tests.CompleteBlocksMatchFragmentedUnalignedStreams
    Sha256Tests.FileStreamingMatchesTheSameKnownAnswer
    Sha256Tests.MillionByteFileMatchesNistKnownAnswerAcrossReadChunks
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    SourceSkyDifferential.KerrPositionAndTangentVariationsMatchIndependentDifferences
    SourceSkyDifferential.MovingFlatCameraMatchesAnalyticLorentzDirectionDerivative
    SourceSkyDifferential.NormalizesNonNullSpatialDirectionAndItsDerivative
    SourceSkyDifferential.DirectionIsInvariantUnderFrequencyAndLongitudinalVariation
    SourceSkyDifferential.ReseedsMetricVariationWithoutInheritedDualMetadata
    SourceSkyDifferential.DeclinesUnrepresentedFrequencyGeometryAndVariation
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    SourceSkyInfinityTrace.FlatPupilMapAndFrequencyAreHandoffIndependent
    SourceSkyInfinityTrace.KerrMapConvergesAcrossHandoffRadiiAndFixedPupilNeighbours
    SourceSkyInfinityTrace.PointSourceHandoffPreservesTheFlatObserverMap
    SourceSkyInfinityTrace.PointSourceHandoffAvoidsVacuumTravelForMovingPhysicalPupils
    SourceSkyInfinityTrace.PointSourceHandoffRetainsOpaqueAndVolumetricSources
    SourceSkyInfinityTrace.InwardDiskFreeProbeCrossesAnExteriorKerrTurn
    SourceSkyInfinityTrace.PointSourceWorkExhaustionAndCancellationHaveNoSourceMap
    SourceSkyInfinityTrace.NonVacuumAndCapturedRaysDoNotClaimVacuumInfinity
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    SourceSkyMap.LocalizedFlatSphereVariationMatchesAnalyticRayFamily
    SourceSkyMap.EndpointVariationPreservesGaugeAndDeclinesGrazingContact
    SourceSkyMap.FlatAngularMapIsIndependentOfSphereRadiusSeedAndFrequency
    SourceSkyMap.KerrCovariantChartVariationsMatchMappedNominalFamily
    SourceSkyMap.RetainsZeroRankDeficiencyAndSignedParity
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    SourceSkyMapTrace.StationaryTranslatedPupilMapIsRadiusIndependent
    SourceSkyMapTrace.MovingPupilMapMatchesAnalyticAberration
    SourceSkyMapTrace.KerrMapConvergesToFixedPupilRetracing
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    SpectralRadianceTest.BlackbodyPeakWavelength
    SpectralRadianceTest.BlackbodyWhitePoint
    SpectralRadianceTest.BlackbodyBinsDelegateToPlanckAuthorityAndRejectInvalidTemperature
    SpectralRadianceTest.RedshiftRebinsILambdaWithGFiveAndGFourBolometricScaling
    SpectralRadianceTest.RedshiftWavelengthShift
    SpectralRadianceTest.SpectralArithmetic
    SpectralRadianceTest.WavelengthBinIndexing
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    SpectralUtilsTests.PhysicalConstantsValid
    SpectralUtilsTests.PlanckRadiancePositive
    SpectralUtilsTests.PlanckRadianceIncreasesWithTemp
    SpectralUtilsTests.PlanckRadianceHandlesInvalid
    SpectralUtilsTests.WienPeakWavelengthReasonable
    SpectralUtilsTests.ColorMatchingPositiveInVisible
    SpectralUtilsTests.YPeaksNearGreen
    SpectralUtilsTests.WavelengthToXYZOutOfRange
    SpectralUtilsTests.XYZToRGBValid
    SpectralUtilsTests.SRGBGammaCorrection
    SpectralUtilsTests.LinearToSRGBClamps
    SpectralUtilsTests.BlackbodyColorTemperature
    SpectralUtilsTests.SunColorReasonable
    SpectralUtilsTests.DopplerFactorZeroVelocity
    SpectralUtilsTests.DopplerFactorReceding
    SpectralUtilsTests.DopplerFactorApproaching
    SpectralUtilsTests.TotalRedshiftCombined
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    SpectralValidationTests.PlanckSpectralRadianceMatchesIndependentCodataEquation
    SpectralValidationTests.WienPeakMatchesIndependentNumericalPlanckMaximum
    SpectralValidationTests.StefanBoltzmannExitanceMatchesIndependentHemisphericPlanckIntegral
    SpectralValidationTests.BlackbodyLawsRejectUnrepresentedDomains
    SpectralValidationTests.DopplerFactorMatchesIndependentLorentzFormula
    SpectralValidationTests.TotalRedshiftComposesGravitationalAndDopplerFactors
    SpectralValidationTests.StaticMetricRedshiftHasThePhysicalDirection
    SpectralValidationTests.KerrDiskTransferMatchesKillingFieldContraction
    SpectralValidationTests.ZamoBranchRemainsTimelikeInsideTheErgosphere
    SpectralValidationTests.ComovingOpacityUsesInvariantAffinePathLength
    SpectralValidationTests.ObserverToSourceTransferPreservesForegroundEmissionOrder
    SpectralValidationTests.OpticallyThinGreyLayerPreservesFirstOrderEmission
    SpectralValidationTests.VisibleDiskRadianceMatchesShiftedPlanckCieIntegration
    SpectralValidationTests.VisibleDiskRadianceReachesRayleighJeansAndWienLimits
    SpectralValidationTests.VisibleDiskReferenceHasUnitPeakAndNeverBrightensAnInvisibleDisk
    SpectralValidationTests.TrueColorDiskBrightnessComesFromTheVisibleBandAlone
    SpectralValidationTests.BlackbodyColourProgressionConsumesIntegratedSpectrum
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    SrgbTransferAuthority.CurveMatchesIndependentIecOracleAcrossBothBranches
    SrgbTransferAuthority.EightBitQuantisationClipsAndDeclinesNonfiniteInputs
    SrgbTransferAuthority.SpectralFacadeDelegatesWithoutChangingClippingSemantics
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    StarEntryTests.ComputeColorProducesValidRGB
    StarEntryTests.ComputeColorUsesTheIntegratedBlackbodyAuthority
    StarEntryTests.HotStarIsBluer
    StarEntryTests.InvalidTemperatureFailsClosedInsteadOfDefaultingToSolar
    StarEntryTests.IntensityFromMagnitude
    StarEntryTests.IntensityMagnitudeRelation
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    StarfieldConfigTests.PointCatalogueProjectionHasNoUnconsumedSamplingControls
    StarfieldConfigTests.OutOfRangeStarCountFailsClosed
    StarfieldConfigTests.NonPositiveMinimumDistanceFailsClosed
    StarfieldConfigTests.UnorderedDistanceDomainFailsClosed
    StarfieldConfigTests.NarrowOrderedDistanceDomainIsPreservedExactly
    StarfieldConfigTests.OutOfRangeMagnitudeLimitFailsClosed
    StarfieldConfigTests.OutOfRangeApertureFailsClosed
    StarfieldConfigTests.NonFiniteScalarFailsClosedWithoutRewritingTheRequest
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    StarfieldGeneratorTests.GeneratesNonEmptyCatalog
    StarfieldGeneratorTests.SpatialIndexOwnsValidatedCatalogueSnapshot
    StarfieldGeneratorTests.EllipticalFilterUsesTheBeamSachsBasis
    StarfieldGeneratorTests.CatalogSizeBounded
    StarfieldGeneratorTests.DirectionVectorsNormalised
    StarfieldGeneratorTests.AllTemperaturesPositive
    StarfieldGeneratorTests.AllDistancesPositive
    StarfieldGeneratorTests.DeterministicWithSameSeed
    StarfieldGeneratorTests.DifferentSeedsDifferentCatalogs
    StarfieldGeneratorTests.NoNaNInCatalog
    StarfieldGeneratorTests.PointFilterRetainsImaxSubpixelOffsets
    StarfieldGeneratorTests.PointFilterMatchesIndependentAngularOracle
    StarfieldGeneratorTests.SpatialIndexIncludesStarsAcrossAngularCellBoundaries
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    StokesVectorTests.UnpolarisedConstruction
    StokesVectorTests.HorizontalPolarisation
    StokesVectorTests.VerticalPolarisation
    StokesVectorTests.CircularPolarisation
    StokesVectorTests.PhysicalConstraint
    StokesVectorTests.PolarisationDegree
    StokesVectorTests.LinearPolarisationDegree
    StokesVectorTests.CircularPolarisationDegree
    StokesVectorTests.EVPAComputation
    StokesVectorTests.IsPhysicalRejectsUnphysical
    StokesVectorTests.NormalisationProjection
    StokesVectorTests.ZeroIntensityHandling
    StokesVectorTests.ArithmeticOperators
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    SymplecticIntegratorTest.HamiltonianConservation_10kSteps
    SymplecticIntegratorTest.EnergyConservation
    SymplecticIntegratorTest.AngularMomentumConservation
    SymplecticIntegratorTest.SymplecticStructurePreserved
    SymplecticIntegratorTest.HorizonTermination
    SymplecticIntegratorTest.EscapeDetection
    SymplecticIntegratorTest.KerrMetricIntegration
    SymplecticIntegratorTest.SingleStepNullCondition
    SymplecticIntegratorTest.IntegratorOrderComparison
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    TensorInverseTests.DiagonalMetricInverseIsExact
    TensorInverseTests.OffDiagonalMetricInverseIsExact
    TensorInverseTests.KerrSchildDeterminantIsMinusOne
    TensorInverseTests.KerrSchildNumericInverseSatisfiesIdentity
    TensorInverseTests.AnalyticInverseMatchesNumericInverse
    TensorInverseTests.ChristoffelSymbolsAreSymmetricInLowerIndices
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    TensorTests.VectorZeroInitialization
    TensorTests.VectorAddition
    TensorTests.VectorSubtraction
    TensorTests.VectorScalarMultiplication
    TensorTests.VectorLength
    TensorTests.VectorUnaryMinus
    TensorTests.MatrixZeroInitialization
    TensorTests.MinkowskiSymmetry
    TensorTests.MinkowskiDiagonal
    TensorTests.MinkowskiSignature
    TensorTests.InnerProductMinkowski
    TensorTests.InnerProductSpatial
    TensorTests.NullVectorInnerProduct
    TensorTests.Tensor3ZeroInitialization
    TensorTests.FlatSpaceChristoffelZero
    TensorTests.ChristoffelSymmetry
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ThinLensCameraTest.CentreRayWithDefaultSampling
    ThinLensCameraTest.DifferentSamplesGiveDifferentRays
    ThinLensCameraTest.CentreApertureSharesPinholeProjectionAndFieldOfView
    ThinLensCameraTest.PupilSamplesSpanFiniteLaunchAndConvergeAtFocus
    ThinLensCameraTest.OversizedPupilDeclinesTheLocalTangentPlane
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    TonemapTests.AcesFitMatchesPublishedRationalSamples
    TonemapTests.AcesFitAnalyticDomainAndSaturationBoundaryArePinned
    TonemapTests.AcesFitIsMonotoneOnNonNegativeRadiance
    TonemapTests.AcesFitIsClippedToDisplayLinearUnitInterval
    TonemapTests.AcesFitNameIsExplicitAndBareAcesDeclines
    TonemapTests.ReinhardAnalytic
    TonemapTests.FilmicAtZero
    TonemapTests.FilmicMonotone
    TonemapTests.FilmicBounded
    TonemapTests.ApplyExposureScaling
    TonemapTests.ApplyAcesFitDispatch
    TonemapTests.ApplyReinhardDispatch
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    TurbulenceTest.MalformedProceduralDomainFailsClosedWithoutRewritingTheRequest
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    Vec4dTest.Arithmetic
    Vec4dTest.IndexedAccess
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    Vec4dTests.DefaultConstructionAllZeros
    Vec4dTests.ParameterisedConstruction
    Vec4dTests.IndexedAccess
    Vec4dTests.IndexedMutation
    Vec4dTests.Addition
    Vec4dTests.Subtraction
    Vec4dTests.ScalarMultiplication
    Vec4dTests.ScalarMultiplicationCommutative
    Vec4dTests.ScalarDivision
    Vec4dTests.CompoundAssignment
    Vec4dTests.Negation
    Vec4dTests.Norm2
    Vec4dTests.IsZero
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    ViewCommandOperational.StrictParsingAndSessionProjection
    ViewCommandOperational.RelativisticJetsDeclineBeforeViewerInitialisation
    ViewCommandOperational.RefinementLadderPreservesRequestedDimensions
    ViewCommandOperational.EquidistantViewerCanZoomToTheAntipode
    ViewCommandOperational.InputStateHandlesPressRepeatReleaseMouseAndScroll
    ViewCommandOperational.SpinRenamesOnlyTheVacuumMetrics
    ViewCommandOperational.AutoPreviewsOnCpuAndLeavesThreadsFree
    ViewCommandOperational.PassSizesFollowTheRateAndAreTracedOnce
    ViewCommandOperational.RefinementTracesEachPassOnce
    ViewCommandOperational.HeldKeyStillPublishesFrames
    ViewCommandOperational.FailedPassKeepsTheLastPictureAndTheViewer
    ViewCommandOperational.SavedViewReloadsAndNeverOverwrites
    PROPERTIES LABELS "Mandatory;Operational"
)

set_tests_properties(
    ViewerDisplayContract.LiveShaderAppliesOnlyExactSrgbTransfer
    ViewerDisplayContract.FilmFinishClosesDisplayLinearRange
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    VolumeAcceptance.TemperatureAmplitudeRetainsRelativeStefanBoltzmannScale
    VolumeAcceptance.SchwarzschildRadialObservablesConvergeToIndependentTransfer
    VolumeAcceptance.KerrPrincipalObservablesConvergeToIndependentTransfer
    VolumeAcceptance.DarkPageThorneInnerBufferRetainsIndependentExtinction
    VolumeAcceptance.OpticallyThinAndCappedLayersPreservePhysicalRayFate
    VolumeAcceptance.RetainedVulkanRadialObservablesMatchIndependentTransfer
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    VolumetricDiskClosure.TruncatedGaussianColumnEqualsDeclaredOpticalDepth
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    VulkanBackend.PortabilityInstanceOptInRequiresAdvertisedExtension
    VulkanBackend.PortabilityDeviceEnablesSubsetWithoutChangingPrecisionOrQueues
    VulkanBackend.PortabilityEnumerationErrorsDeclineBeforeCreation
    VulkanBackend.Fma32DeviceAdmissionRequiresAdvertisedFeatureAndEveryFloatControl
    VulkanBackend.PortabilityCreationFailuresRemainExplicit
    VulkanBackend.PipelineCacheImportRequiresExactDeviceIdentityAndHeader
    VulkanBackend.PipelineCacheImportRejectsOversizeWithoutTruncation
    VulkanBackend.KernelPrecisionDeclinesUnsupportedFloat64AndMalformedInstructions
    VulkanBackend.KernelPrecisionDeclinesFmaBeforeDriverWorkUnlessBinary32WasEnabled
    VulkanBackend.EnumerationReportsInsteadOfThrowing
    VulkanBackend.HostMemoryPreferencePreservesCompatibleHeapAndCoherence
    VulkanBackend.BufferAllocationLimitCountsActualResidencyAndPreservesExistingBuffers
    VulkanBackend.SlangKernelMatchesCpuReference
    VulkanBackend.WorkerThreadDispatchTearsDownSafely
    VulkanBackend.DeviceSelectionIsStrictAndRangeChecked
    VulkanBackend.IdenticalKernelWordsReusePipelineAcrossBuffers
    VulkanBackend.IndependentPairCompletesDistinctKernelsAndRejectsSharedBuffers
    VulkanBackend.TimestampSpansBoundWrapAndInvalidCounters
    VulkanBackend.SubmissionErrorsDoNotImplyIdleCompletion
    PROPERTIES LABELS "Mandatory;Operational"
)

set_tests_properties(
    WalkerPenrose.MalformedIntegratorStepDomainFailsClosed
    WalkerPenrose.BoyerLindquistInitialDataAndAxisExitDeclineWithoutSubstitution
    WalkerPenrose.ImaginaryPartEqualsKillingYanoContraction
    WalkerPenrose.PolarisationStaysOrthogonalAndNormalisedUnderTransport
    WalkerPenrose.ConstantConservedAlongKerrGeodesics
    WalkerPenrose.SchwarzschildEquatorialPerpendicularTransportsRigidly
    WalkerPenrose.FlatSpacePolarisationIsConstantInCartesian
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    WalkerPenroseLivePath.ConservesConstantAndOrthonormality
    WalkerPenroseLivePath.AgreesWithOracleAcrossCharts
    WalkerPenroseLivePath.TransportedVectorRotatesStokesByEvpa
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    WindowsWorkload.SmallRenderNeedsFarLessThanTheOldTwelveGiB
    WindowsWorkload.EstimateGrowsWithTheWorkAndNeverWraps
    WindowsWorkload.AdmissionKeepsTwoGiBFreeAndCapsTheJob
    WindowsWorkload.RetainedVulkanStillNeedsTwelveGiBFree
    WindowsWorkload.LowImpactKeepsHalfTheProcessorsAndRepeatsSafely
    PROPERTIES LABELS "Mandatory;Operational"
)

set_tests_properties(
    XyzSrgbAuthority.MatchesIndependentPrimaryWhiteDerivation
    XyzSrgbAuthority.PreservesExtendedGamutAndPropagatesNonfiniteInputs
    XyzSrgbAuthority.BlackbodyColourFacadeDelegatesToTheExactTransform
    PROPERTIES LABELS "Mandatory;Correctness"
)

set_tests_properties(
    CameraWorldlineTest.InvalidInternalWorldlineFailsClosed
    CameraWorldlineTest.RestScreenRayAndWorldlineComposeOverLensModels
    CameraWorldlineTest.ZeroVelocityIsExactlyRepresented
    CpuAlcubierreAcceptance.PublicCentreRaysMatchIndependentFiniteAxialOrbits
    CpuTraceBoundary.HorizonlessKerrSchildFamiliesKeepTheirNativeTraceChart
    CpuTraceBoundary.LateMinimumStepsPreserveAnalyticAffineAndJacobiLength
    CpuTraceBoundary.PastRadialHorizonIsAnAcceptedFiniteOutgoingEvent
    CpuTraceBoundary.RejectedOutwardRayNearHorizonDoesNotInventCapture
    CpuTraceBoundary.UnrepresentedPastHorizonLaunchDeclinesBeforeIntegration
    EllisFiniteSky.CriticalAndInvalidLaunchesReturnToTheCartesianTracer
    EllisFiniteSky.MatchesCartesianTraceOfBoostedDisplacedCameraOnBothSheets
    EllisFiniteSky.MatchesIndependentProperDistanceQuadratureAcrossTheCriticalCurve
    FilmSimulationTest.BlackStaysBlackUnlessTheLiftedPresetIsChosen
    FilmSimulationTest.DefaultAndPresetConfigsUseOnlyRepresentedControls
    FilmSimulationTest.DisabledGrainRequiresNeutralControls
    FilmSimulationTest.DisabledHalationRequiresNeutralControls
    FilmSimulationTest.DisabledVignetteAndBloomRequireNeutralControls
    FilmSimulationTest.Exposure_Negative_Darkens
    FilmSimulationTest.Exposure_Positive_Brightens
    FilmSimulationTest.FilmBloomConservesEnergy
    FilmSimulationTest.FilmHalosRetainDistinctHighlightColoursAndSpatialScales
    FilmSimulationTest.FullPipeline_DoesNotCrash
    FilmSimulationTest.GrainIsIndependentAtLongLagsAndRepeatableByFrame
    FilmSimulationTest.Grain_AddsNoise
    FilmSimulationTest.Grain_DifferentFrames_DifferentNoise
    FilmSimulationTest.Grain_NonNegativeResult
    FilmSimulationTest.Halation_AffectsBrightAreas
    FilmSimulationTest.Halation_RedBias
    FilmSimulationTest.InterstellarPresetSetsImplementedLookControls
    FilmSimulationTest.Interstellar_Preset
    FilmSimulationTest.MalformedControlFailsClosedAtPipelineBoundary
    FilmSimulationTest.OutputClamped_0_1
    FilmSimulationTest.PanoramaHighlightWrapsAcrossLongitude
    FilmSimulationTest.ParallelFilmPreservesSerialGrainAndAllPasses
    FilmSimulationTest.Saturation_Zero_Grayscale
    FilmSimulationTest.SpaceOdysseyPresetUsesLowerGrain
    FilmSimulationTest.Vignette_CenterUnchanged
    FilmSimulationTest.Vignette_DarkensCorners
    KernelBeam.BeamFlagWiresDeviationWithoutMovingDefault
    KerrFiniteImage.DeclinesInvalidOrCoplanarDiskInputs
    KerrFiniteImage.DenseCrossingsKeepTheBisectionGrid
    KerrFiniteImage.DensePhotonOrbitSurvivesStepRetryAndClockChanges
    KerrFiniteImage.HalfStepsMatchFreshRotatingSeries
    KerrFiniteImage.RadialClockMatchesExactTravelAcrossLargeRadiusRatios
    KerrFiniteImage.RotatingLaunchesMatchIndependentSeparatedTransport
    KerrFiniteImage.TailFittedStepsMatchFreshDenseTransport
    MorrisThorneTracerTest.CentralRayTerminatesAtExplicitThroatBoundary
    MorrisThorneTracerTest.DeflectionFallsQuadraticallyWithImpactParameter
    MorrisThorneTracerTest.EdgeRayEscapes
    PointSourceDetector.AdjacentFourByFourBeamsShareOneImageDiscovery
    PointSourceDetector.BulkFailureAndCancellationNeverPublishPartialRadiance
    PointSourceDetector.BulkProbesPreserveScalarRefinementAndRadiance
    PointSourceDetector.BulkProbesPreserveSharedAndOriginalCoordinateTransforms
    PointSourceDetector.CacheRetainsClosePhysicalCoordinatesWithBoundedLookupWork
    PointSourceDetector.DisconnectedVisibilityIslandAndStripeUseActualImageVisibility
    PointSourceDetector.ExhaustionCancellationAndFailedTracesHaveNoPartialRadiance
    PointSourceDetector.FailedSharingHasABoundedBudgetBeforeOriginalHiddenPackets
    PointSourceDetector.FoldKeepsBothImagesOfTheSameCatalogueEntry
    PointSourceDetector.FoldOwnershipSurvivesRotationTranslationAndTighterRefinement
    PointSourceDetector.FourByFourProbeLoanPreservesCachedRaysAndCancellation
    PointSourceDetector.GroupNeverPublishesEarlierLeavesAfterFailureOrCancellation
    PointSourceDetector.GroupSplitsAnUnrepresentedGapAndKeepsOriginalOutputOrder
    PointSourceDetector.HighWindingKerrLongitudeSlopeStaysNegative
    PointSourceDetector.ImageFrequencyAndTransmissionAreAppliedOnce
    PointSourceDetector.LargeSharedRegionMatchesOriginalMovingKerrPackets
    PointSourceDetector.LongitudeWindowWeightPreservesWrappedSourceOwnership
    PointSourceDetector.MovingKerrFluxMatchesIndependentSeparatedImageAndBand
    PointSourceDetector.NewlyDetectedHiddenRegionRetainsOriginalSamplingDepth
    PointSourceDetector.OriginalGaussianOwnsSharedEdgesAndRejectsOutsideSupport
    PointSourceDetector.PolynomialFoldResolvesCloseImagesBetweenTheCoarseNodes
    PointSourceDetector.RetainedFixedPupilPreservesFourLaunchColumns
    PointSourceDetector.RetainedMovingKerrFluxMatchesIndependentSeparatedImageAndBand
    PointSourceDetector.RetainedRotatingIsolatedStarMatchesIndependentSharedRegionBrightness
    PointSourceDetector.RotatingIsolatedStarMatchesIndependentSharedRegionBrightness
    PointSourceDetector.SharedDiscoveryDeclinesMalformedExhaustedAndCancelledBatches
    PointSourceDetector.SharedDiscoveryDeclinesUncertainOriginalSupportOwnership
    PointSourceDetector.SharedDiscoveryPreservesDistinctGaussianShapesAndTransfer
    PointSourceDetector.SharedFilmOmissionPreservesOriginalErrorsAndFallback
    PointSourceDetector.SharedTerminalCellChargesOmissionToEachOriginalBeam
    PointSourceDetector.SiblingBoundsChargeOneOriginalGaussianAndKeepRefusedVisits
    PointSourceDetector.SignedPolarPhaseUsesFirstEquatorInTravelDirection
    PointSourceDetector.ThousandFootprintsShareDiscoveryWithoutChangingTheirKernels
    PointSourceDetector.VisibleTerminalCellsUseTheOriginalFootprintAllowance
    RayBundleTest.BundleFiniteAndDeterministicKerr
    RayBundleTest.CurvatureStencilPreservesMassScaleAndBothSpinSigns
    RayBundleTest.CurvatureStencilStaysInsideTheActualKerrChartDomain
    RayBundleTest.FlatSpaceBundleMagnificationIsUnity
    RayBundleTest.KretschmannMatchesOracleKerrEquatorial
    RayBundleTest.KretschmannMatchesOracleKerrOffEquatorial
    RayBundleTest.KretschmannMatchesOracleSchwarzschild
    RayBundleTest.MagnificationComesOnlyFromJacobiMap
    RayWorkQueue.ConcurrentCallersKeepTheirOwnResults
    RayWorkQueue.IndependentRaysOverlapAndReturnInRequestOrder
    RayWorkQueue.RejectsUnboundedWorkBeforeCallingTracer
    RayWorkQueue.WorkerFailureDrainsBatchAndQueueRemainsUsable
    SchwarzschildFiniteSky.DeclinesCriticalAndInvalidLaunches
    SchwarzschildFiniteSky.MatchesCartesianTraceOfBoostedDisplacedCameraAcrossTheShadow
    SchwarzschildFiniteSky.MatchesPlanarOrbitAcrossMassAndTurningBranches
    SchwarzschildFirstDisk.DeclinesCoplanarAmbiguousEdgeAndNonNullSamples
    SchwarzschildFirstDisk.FollowsHolesAndTurnsWithRetardedIngoingTime
    SchwarzschildFirstDisk.MovingPupilMatchesCartesianFirstEventsAndFrequencyTransfer
    SessionSky.ChosenImageAppearsTheRightWayRound
    SessionSky.OneLostRayIsCountedAndASecondStopsTheFrame
    SessionSky.RefusedDeviceWorkIsNeverALostRay
    SessionSky.UnusableImagesAreRefusedByName
    ShadowBoundary.KerrNearExtremalMatchesBardeenWithinOnePixelAt1080p
    ShadowBoundary.RetainedFp32ProductsKerrNearExtremalBardeenBoundaryAt1080p
    ShadowBoundary.RetainedFp64ProductsKerrNearExtremalBardeenBoundaryAt1080p
    ShadowBoundary.SchwarzschildCriticalImpactParameterMatchesAnalyticAt1080p
    SkyFootprint.NeighboursAndProbesMeasureTheSameLinearMap
    SkyFootprint.SavedFormKeepsWidthsAxisAndSheet
    SkyFootprint.WidthsAreTheSingularValuesOfTheCell
    SkyFrequency.RatioMatchesStaticAndMovingObservers
    SkyFrequency.ShiftFollowsPlanckRadianceAndLeavesUnityAlone
    SkyImage.BytesDecodeFromSrgbToLinearLight
    SkyImage.FilteringKeepsAUniformSkyAndTheSphericalMean
    SkyImage.LongitudeGrowsToTheLeftAsSeenFromInside
    SkyImage.SeamAndPolesAreContinuous
    SkyImage.WideFootprintsNeitherMissNorOverstateAStar
    SpectralEmissionTest.BlackbodyColourDirection
    SpectralEmissionTest.BolometricDiskAuthorityAppliesExactlyOneGFourthFactor
    SpectralEmissionTest.BolometricModeAppliesExactlyOneGFourthIntensityFactor
    SpectralEmissionTest.DopplerShiftDirection
    SpectralEmissionTest.EveryVisibleWeightMatchesScalarIncludingRoundingBoundaries
    SpectralEmissionTest.FixedNodesMatchDirectVisibleBandIntegrationExactly
    SpectralEmissionTest.MotionBlurAveragesNonlinearTemporalRadiance
    SpectralEmissionTest.SpinDisplayFormat
    TerminalSky.RadialRaysKeepTheirAxisAndSolversShareOneFrame
    PROPERTIES LABELS "Mandatory;Correctness;Rendering"
)

set_tests_properties(
    DispatchGovernor.BandsNeverExceedRemainingRowsNorDropBelowOne
    DispatchGovernor.CancellationStopsBetweenContinuationsAndBeforePublication
    DispatchGovernor.CheapContinuationPhasesCannotHideThePeakSoftSizingFeedback
    DispatchGovernor.ContinuationExhaustionNeverImplicitlyCompletesOrAdvancesSample
    DispatchGovernor.ContinuationReadbackRejectsStaleOrUncommittedState
    DispatchGovernor.ContinuationsPreserveFourCameraSamplesAndPublishOnce
    DispatchGovernor.DisabledAdaptationPreservesCapsAndIgnoresOrdinaryFeedback
    DispatchGovernor.EveryContinuationTimingEnforcesThePhysicalSafetyBoundary
    DispatchGovernor.ExpensivePrecisionAndBundleWorkloadsUseTheStrictPhysicalFootprint
    DispatchGovernor.FilmMaskRequiresInactiveCameraAndZeroAttempts
    DispatchGovernor.FirstBandUsesTheMinimumFullWidthRowBeforeMeasurement
    DispatchGovernor.GrowthPerStepIsBoundedByTheCap
    DispatchGovernor.HostTimeDecidesWithoutAPossibleDeviceTime
    DispatchGovernor.InvalidTimingAndIrreducibleOvershootDecline
    DispatchGovernor.LateContinuationOvershootReplaysChildrenFromBothZeroOrdinals
    DispatchGovernor.LearnedAreaNormalisesAcrossBandWidths
    DispatchGovernor.MeasuredSafetyCapRetainsUsefulWorkAndBoundsRepeatedOvershoots
    DispatchGovernor.NearTargetLatencyStillGrowsWholeBands
    DispatchGovernor.OnePixelSafetyBoundaryRemainsFatalWithStickyFallback
    DispatchGovernor.OnlyPhysicalTerminalReadbackCanFinalizeWithoutChangingTrajectory
    DispatchGovernor.OrdinaryPrecisionBoundsSurviveGrowthAndDisabledAdaptation
    DispatchGovernor.OvershootHalvesTheObservedWork
    DispatchGovernor.RegionExecutionPropagatesCancellationAndBoundaryErrors
    DispatchGovernor.SafetyFallbackRestartsAllSamplesWithExactPixelCoverage
    DispatchGovernor.StrictCapsApplyToEveryTailEvenWithoutAdaptation
    DispatchGovernor.TargetDefaultsWhenTheEnvironmentIsUnset
    DispatchGovernor.TargetFailsLoudOnGarbageNegativesAndNonFinite
    DispatchGovernor.TargetHonoursTheOverrideIncludingZero
    DispatchGovernor.TruncatedTailBandFeedsBackOnlyItsOwnWork
    DispatchGovernor.ZeroMeasurementFallsBackToMinimumWork
    DisplayBuffer.MalformedDimensionsAndTilesFailClosed
    DisplayBuffer.NonFiniteRadianceIsIdentifiedBeforeEncoding
    DopplerToggleTest.SuppressionCollapsesDiskAsymmetry
    EXRRoundTripTests.HDRGradientSurvivesWriteAndRead
    EXRRoundTripTests.MalformedBufferShapesAreRejectedByEveryPublicWriter
    EXRRoundTripTests.NonFiniteRadianceIsRejected
    EXRRoundTripTests.PngDeclaresItsSrgbEncode
    EXRRoundTripTests.PpmRgbaBoundaryAppliesExactlyOneSrgbEncode
    EXRRoundTripTests.WriteFailsCleanlyOnBadPath
    GeodesicTracerRedshift.NearExtremalInnerDiskEmissionRemainsFinite
    GeodesicTracerTest.BasicTracing
    GeodesicTracerTest.CameraRayGeneration
    GeodesicTracerTest.Construction
    GeodesicTracerTest.DiskIntersection
    GeodesicTracerTest.EscapeToInfinity
    GeodesicTracerTest.HorizonCapture
    GeodesicTracerTest.InvariantFrequencyTransferSelectsTheCircularEmitterBranch
    GeodesicTracerTest.KerrMetricTracing
    GeodesicTracerTest.LiveDiskCrossingCarriesTransportedPhysicalStokesOrientation
    GeodesicTracerTest.LiveDiskTemperatureUsesFullPageThorneProfile
    GeodesicTracerTest.LiveDiskTemperatureUsesZeroTorqueShakuraSunyaevProfile
    GeodesicTracerTest.NoNumericalFailures
    GeodesicTracerTest.PolarisationGaugeRemainsRegularAtPastHorizonCapture
    GeodesicTracerTest.TracingPerformance
    GeodesicTracerVolumetric.OpticallyThinTransferIsNotDiscardedAtCompositionBoundary
    GeodesicTracerVolumetric.ProceduralTurbulenceAltersLiveTransferDeterministically
    GeodesicTracerVolumetric.RedshiftAndDopplerReachTheLiveVolumeSource
    GeodesicTracerVolumetric.SeparatedMovingKerrMatchesRefinedCartesianTransfer
    GeodesicTracerVolumetric.SeparatedVolumeIntegratesRadialColumnAcrossEmptyEndpoints
    GeodesicTracerVolumetric.TransferAccumulatesAcrossEveryTraversedSegment
    KernelTrace.ActualTraceClipsJacobiAndRetainsInvalidSamplesAcrossRungs
    KernelTrace.ActualTraceFiniteSphereExcludesLaterDiskAndVolumeAcrossRungs
    KernelTrace.CompensatedRungTracksFp64AtLeastAsWellAsFp32
    KernelTrace.Fp64RungAgreesWithFp32OnKerrScene
    KernelTrace.KerrRenderIsFiniteNonConstantWithBoundedShadow
    MemoryGovernor.EnvironmentOverrideResolvesBudget
    MemoryGovernor.MalformedOverrideDeclinesInsteadOfBorrowingTheDeviceBudget
    MemoryGovernor.OverheadLargerThanUsableBudgetDeclines
    MemoryGovernor.SmallerBudgetYieldsSmallerTile
    MemoryGovernor.TileNeverExceedsImageExtent
    MemoryGovernor.TinyBudgetDeclinesLoudly
    MemoryGovernor.TwoGigabyteBudgetSeatsAWorkableTile
    MemoryGovernor.WorkingSetMatchesTheDerivedTile
    OutputReplacementTests.EveryImageWriterReplacesAnExistingTarget
    OutputReplacementTests.FailedWriteKeepsThePreviousFileAndNoTemporary
    OutputReplacementTests.LongNonAsciiPathIsWritten
    PNGWriterTest.DecodeRoundTripMatchesSRGBEncoding
    PNGWriterTest.EmptyBuffer
    PNGWriterTest.GammaCorrection
    PNGWriterTest.LargeImage
    PNGWriterTest.MalformedBufferShapesAreRejected
    PNGWriterTest.NonFiniteRadianceIsRejected
    PNGWriterTest.NullPixels
    PNGWriterTest.ParallelStripsProduceOneCheckedStreamWithExactRgbAndLinearAlpha
    PNGWriterTest.WriteImageBuffer
    PNGWriterTest.WriteImageBufferRGBA
    PNGWriterTest.ZeroSizeBuffer
    PixelSampling.EmitsExactlyEveryRequestedNonSquareCount
    PixelSampling.NonPositiveInputFailsClosed
    PixelSampling.NonSquareCountsCoverBothAxesWithoutRemainderBias
    PixelSampling.PatternIsDeterministic
    ProgressTrackerTest.QuietWorkerWaveUpdatesEtaAndRestartClearsItsHistory
    ProgressTrackerTest.WorkerCompletionBurstRetainsItsTracingTime
    RenderCommandParse.BackendVulkanDeclinesMetricOffTheRenderPath
    RenderCommandParse.CliCpuOverridesLowerLayerVulkanBackend
    RenderCommandParse.DevelopGrainUsesAbsoluteFrameEvenWhenExtracted
    RenderCommandParse.DevelopMatchesShutterAndStillAndPreflightsTheRange
    RenderCommandParse.DevelopRestoresPanoramaBoundaryFromLinearSource
    RenderCommandParse.DeviceStopEndsEveryCommandWithAnError
    RenderCommandParse.ExplicitGpuRequestRunsVulkanWhenDevicePresent
    RenderCommandParse.ReusedCommandDoesNotRetainAnEarlierGpuRequest
    RenderCommandParse.SequenceNamedShotMatchesCrossCutRangeWithoutBleed
    RenderCommandParse.SequencePlanPricesOrbitWithoutPublishingFrames
    RenderCommandParse.SequencePreflightsAndReproducesAbsoluteStillFrames
    RenderEvidence.DeviceIdentityEscapesJsonWithoutChangingItsValue
    RenderEvidence.DiskRadianceNamesItsLawAndReference
    RenderEvidence.RetainedWireRecordsFeedAttestationControls
    RenderSessionProbe.BackendAutoPublishesCpuWithNoIcd
    RenderSessionProbe.CameraShutterResolvesLinearStillsBeforeDisplayAndCancelsCleanly
    RenderSessionProbe.CancellationInterruptsAnActivePrivateRayBeforePublication
    RenderSessionProbe.CompletionCallbackCanReenterLifecycleWithoutDeadlock
    RenderSessionProbe.CpuKerrRenderProducesValidPngAndExr
    RenderSessionProbe.CpuKerrRenderProducesValidPpmThroughTheOwnedWriter
    RenderSessionProbe.CpuMorrisThorneRenderCompletes
    RenderSessionProbe.CpuPolarisationModeConsumesTransportedDiskStokes
    RenderSessionProbe.CpuThinDiskDisplacedKerrPupilMatchesIndependentLinearRadiance
    RenderSessionProbe.CpuThinDiskPublishedLinearChannelsMatchIndependentFirstEventPhysics
    RenderSessionProbe.DiskSpotRetardedRadianceMatchesIndependentEventsAndCachedShutter
    RenderSessionProbe.DiskSpotVulkanRetainsEmissionTimeOnMapHits
    RenderSessionProbe.EveryRegisteredCpuMetricCompletesAFrame
    RenderSessionProbe.ExhaustedNonKerrRayCannotPublishACompletedBlackFrame
    RenderSessionProbe.ExtendedDiskCrossingsMatchIndependentRaysAndInvalidateCachedSky
    RenderSessionProbe.FailingTilePreviewReportsOneWarningAndKeepsRendering
    RenderSessionProbe.FilmAffectsDisplayOutputButNeverLinearExr
    RenderSessionProbe.FlatTextureMatchesIntegratedMovingThinLens
    RenderSessionProbe.FlatTextureRefusesFailedDeviceLaunchWithoutPublishing
    RenderSessionProbe.FullFisheyeMatchesIntegratedRaysAndMasksOnlyBeyondAntipode
    RenderSessionProbe.LaterGoodCameraSampleCannotEraseCpuNumericalFailure
    RenderSessionProbe.NumericalRayFailureKeepsCpuTilesPrivateAndPreventsOutput
    RenderSessionProbe.OnePointRegionFeedsConcurrentDeviceProbesAndCancelsPrivately
    RenderSessionProbe.OrbitCacheBoundsPlanMetadataAndPromotesRecentViews
    RenderSessionProbe.OrbitCacheChargedAndCosmologicalMapsFollowThePhysicalScene
    RenderSessionProbe.OrbitCacheEllisMatchesBothSheetsAndRejectsChangedGeometry
    RenderSessionProbe.OrbitCacheFileVerifiesAndReplaysLinearDiskAndSky
    RenderSessionProbe.OrbitCacheMatchesIndependentRotatedKerrCameraAndShutter
    RenderSessionProbe.OrbitCacheRejectsUnsupportedScenesAndDiscardsCancelledMap
    RenderSessionProbe.OrbitCacheRevisitsViewsAndEvictsByBytesInAccessOrder
    RenderSessionProbe.OrbitCacheRollReusesOnlySymmetricCameraGeometry
    RenderSessionProbe.OrbitCacheShutterMatchesOrderedSpatialMeansOnBuildAndReplay
    RenderSessionProbe.OrbitCacheSkyFrameMatchesFullEulerianProjection
    RenderSessionProbe.OrbitCacheSkyRotationsAreSheetLocalAndIntegrateBeforeDisplay
    RenderSessionProbe.OrbitCacheSphericalFrameMatchesRotatedEulerianRays
    RenderSessionProbe.OrbitCacheSphericalShutterMatchesIndependentThinLensAndFile
    RenderSessionProbe.OrbitCacheThermalShutterMatchesIndependentLinearExposures
    RenderSessionProbe.OrbitCacheVolumePreservesForegroundAndRejectsChangedAtmosphere
    RenderSessionProbe.PhysicalPointBlocksPreservePartialEdgesAndNonSquareSamples
    RenderSessionProbe.PhysicalPointDetectorCompletesAMovingThinLensKerrFrame
    RenderSessionProbe.PhysicalPointRollPreservesQuarterTurnAndShutterRadiance
    RenderSessionProbe.PointStarfieldRejectsValuesItsGeneratorWouldClamp
    RenderSessionProbe.PolarisedRequestsDeclineAndTwoSheetIsRepresented
    RenderSessionProbe.RetardedRingsMatchIndependentDiskTransferAndCachedShutter
    RenderSessionProbe.RollingShutterMatchesIndividualExposuresAcrossUnevenBands
    RenderSessionProbe.RollingShutterVulkanMatchesFullRetainedFrames
    RenderSessionProbe.SceneEvidenceBindsCanonicalTypedConfiguration
    RenderSessionProbe.SequenceCatalogueSharesImmutableSnapshotsAndRejectsInvalidRequests
    RenderSessionProbe.SharedCpuRowsPublishWholeClippedTilesOnce
    RenderSessionProbe.StartIsAsynchronousAndCancellationIsTerminalWithoutOutput
    RenderSessionProbe.TypedNumericBoundariesMatchTheExternalConfigurationBoundary
    RenderSessionProbe.VulkanThinDiskPublishedLinearChannelsMatchIndependentFirstEventPhysics
    StarfieldPointTest.BeamAccumulationFiniteAndNonConstant
    StarfieldPointTest.BeamFootprintSuppressesStarFlicker
    StarfieldPointTest.CatalogueMeetsSizeFloorAndIsFinite
    StarfieldPointTest.CataloguePreservesTheRequestedCount
    StarfieldPointTest.EllipticalFootprintUsesBothAxesAndOrientation
    StarfieldPointTest.ImaxCatalogueIndexFitsTheTwoGigabyteOperatingEnvelope
    StarfieldPointTest.SpatialIndexMatchesExhaustiveBeamOracle
    TileScheduler.CompletionLedgerIsIdempotentAndResetRetainsGroups
    TileScheduler.DefaultGroupsRetainTheOriginalSpiralSequence
    TileScheduler.ParallelAcquisitionNeverDuplicatesAGroupOrTile
    TileScheduler.ReinitialiseResetsCompletionLedger
    TileScheduler.WorkGroupsPreserveEveryOriginalTileAndOwnEachRegionOnce
    ViewCommandOperational.CommittedFrameRemainsCoherentDuringRefinementAndReinitialisation
    ViewCommandOperational.HeadlessRefinementProducesASynchronisedFrame
    ViewCommandOperational.SoleRefinementPublishesExactRequestedDimensions
    ViewCommandOperational.VulkanRefinementPublishesProgressiveFrames
    VulkanRenderSession.CapabilityBoundaryAcceptsRepresentedSceneSemantics
    VulkanRenderSession.CapabilityBoundaryRejectsUnrepresentedSceneSemantics
    VulkanRenderSession.CombinedParitySceneRetainsResolvedImageStructure
    VulkanRenderSession.CompensatedRungRendersOnAnyDevice
    VulkanRenderSession.ConstrainedBudgetDeclinesRatherThanChangingBackground
    VulkanRenderSession.ContinuationRendererPublishesOnlyCompleteFramesWithinActualBudget
    VulkanRenderSession.CpuVulkanAgreeOnKerrGeometryWithinStatisticalBounds
    VulkanRenderSession.CpuVulkanAgreeOnMorrisThorneGeometryWithinStatisticalBounds
    VulkanRenderSession.CpuVulkanPointCatalogueAgreeOnFlatScene
    VulkanRenderSession.DirectEllisRollAndSheetGainsFollowEachEscape
    VulkanRenderSession.DirectEllisSkyMatchesCpuFootprintsOnBothSheets
    VulkanRenderSession.DirectSequenceRefreshesSameSizePointCatalogue
    VulkanRenderSession.DirectWarpFullFisheyeMatchesRotatedFlatSky
    VulkanRenderSession.DirectWarpMovingThinLensMatchesRotatedFlatSky
    VulkanRenderSession.DirectWarpPanoramaMatchesRotatedFlatSky
    VulkanRenderSession.DispatchSubdivisionPreservesExactCameraAndCatalogueOutput
    VulkanRenderSession.FlatTextureUsesDeviceLaunchAndMatchesIntegratedMovingThinLens
    VulkanRenderSession.Fp64RungRendersOrDeclinesLoudly
    VulkanRenderSession.IndexedPointCatalogueReachesLiveKernel
    VulkanRenderSession.Kerr160x120CompletesAcrossMultipleGovernedTiles
    VulkanRenderSession.KerrNearExtremalBardeenBoundaryAt1080p
    VulkanRenderSession.NonSquareMultisamplingCameraAndLensReachLiveKernel
    VulkanRenderSession.OrbitCacheSeparatesDeviceTransportFromCpuAndReusesEscapes
    VulkanRenderSession.OrbitCacheSphericalTiltReplaysWithoutDeviceDispatch
    VulkanRenderSession.ProceduralVolumetricTurbulenceReachesLiveKernel
    VulkanRenderSession.RetainedFullFisheyeMatchesRotatedFlatSky
    VulkanRenderSession.RetainedMovingThinLensKerrDetectorMatchesCpuLinearRadiance
    VulkanRenderSession.RetainedPanoramaMatchesRotatedFlatSky
    VulkanRenderSession.RetainedRolledThinLensKerrDetectorMatchesCpuLinearRadiance
    VulkanRenderSession.ThinAndVolumetricDopplerSuppressionAffectLiveEmission
    VulkanRenderSession.ZeroActiveTracePreservesRadianceAcrossPrecisionRungs
    PROPERTIES LABELS "Mandatory;Operational;Rendering"
)

