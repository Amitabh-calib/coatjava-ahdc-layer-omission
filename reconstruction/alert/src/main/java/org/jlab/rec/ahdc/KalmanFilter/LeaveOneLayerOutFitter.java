package org.jlab.rec.ahdc.KalmanFilter;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Objects;

import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.CholeskyDecomposition;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.RealVector;
import org.jlab.clas.pdg.PDGParticle;
import org.jlab.geom.prim.Point3D;
import org.jlab.rec.ahdc.AHDCCluster.AHDCCluster;
import org.jlab.rec.ahdc.AHDCCluster.AHDCClusterFinder;
import org.jlab.rec.ahdc.DocaCluster.DocaCluster;
import org.jlab.rec.ahdc.DocaCluster.DocaClusterRefiner;
import org.jlab.rec.ahdc.HelixFit.HelixFitJava;
import org.jlab.rec.ahdc.HelixFit.HelixFitObject;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.ahdc.PreCluster.PreClusterFinder;
import org.jlab.rec.alert.Track.Track;
import org.jlab.rec.alert.Track.TrackCandidate;

/**
 * Eight diagnostic fits with one complete AHDC layer omitted from each fit.
 *
 * <p>The input is the final nominal track's accepted hit membership and its fixed
 * external beam/ATOF measurements. These associations are conditional inputs:
 * this class does not remove selection dependence from the preceding nominal
 * reconstruction. Within those fixed inputs, the omitted layer is absent from
 * seed construction, measurement updates, covariance initialization, and fit
 * quality. It enters only the final geometrical residual evaluation.</p>
 *
 * <p>No nominal state, fitted covariance, residual, or mutable Hit is reused.
 * There is no extra hit cleaning. The native helix seeding and Kalman primitives
 * are reused, with explicit degree normalization on the seed's fallback paths;
 * successful finite output is not a claim of global
 * nonlinear-fit convergence or of an independently validated native seed. Strict
 * propagation rejects exhaustion of the native step budget before its existing
 * closest-approach stopping criterion, without changing ordinary reconstruction.</p>
 */
public final class LeaveOneLayerOutFitter {

    public static final int NOT_RUN = 0;
    public static final int SUCCESS = 1;
    public static final int NO_OMITTED_HITS = -1;
    public static final int NOT_ENOUGH_HITS = -2;
    public static final int SEED_FAILED = -3;
    public static final int FIT_FAILED = -4;
    public static final int PREDICTION_FAILED = -5;

    private static final int[][] LAYERS = {
        {1, 1}, {2, 1}, {2, 2}, {3, 1}, {3, 2}, {4, 1}, {4, 2}, {5, 1}
    };

    public record Residual(int hitId, double predictedDoca, double residual) { }

    public record Result(int fitId, int trackId, int superlayer, int layer,
                         int status, int nHits, int nOmitted, int nSeedClusters,
                         Track fittedTrack, List<Residual> residuals) {
        public Result {
            residuals = List.copyOf(residuals);
        }
    }

    private final PDGParticle particle;
    private final int iterations;

    public LeaveOneLayerOutFitter(PDGParticle particle, int iterations) {
        this.particle = Objects.requireNonNull(particle, "particle");
        if (iterations <= 0) {
            throw new IllegalArgumentException("iterations must be positive");
        }
        this.iterations = iterations;
    }

    /**
     * Return one attempted-fit record per layer, including unsuccessful fits.
     * IDs are {@code firstFitId} through {@code firstFitId + 7}; the caller owns
     * event-wide ID allocation. Distances are mm and momenta are MeV/c, matching
     * the existing AHDC Kalman implementation. {@code magfield} has the same
     * units/convention as {@link KalmanFilter#propagation}.
     */
    public List<Result> fit(Track nominal, int firstFitId, double magfield,
                            boolean vertexDefined, double vertexZ) {
        Objects.requireNonNull(nominal, "nominal");
        List<Hit> inputHits = new ArrayList<>(nominal.getHits());
        List<Result> results = new ArrayList<>(LAYERS.length);
        for (int index = 0; index < LAYERS.length; index++) {
            results.add(fitLayer(nominal, inputHits, firstFitId + index,
                    LAYERS[index][0], LAYERS[index][1], magfield,
                    vertexDefined, vertexZ));
        }
        return List.copyOf(results);
    }

    private Result fitLayer(Track nominal, List<Hit> inputHits, int fitId,
                            int superlayer, int layer, double magfield,
                            boolean vertexDefined, double vertexZ) {
        int nOmitted = 0;
        for (Hit hit : inputHits) {
            if (isLayer(hit, superlayer, layer)) nOmitted++;
        }
        int nHits = inputHits.size() - nOmitted;
        int trackId = nominal.get_trackId();
        if (nOmitted == 0) {
            return failure(fitId, trackId, superlayer, layer, NO_OMITTED_HITS,
                    nHits, nOmitted, 0);
        }
        // The native residual chi2 uses nHits - 3. Do not publish a fit with an
        // undefined/nonpositive denominator, even if a seed can be formed.
        if (nHits <= 3) {
            return failure(fitId, trackId, superlayer, layer, NOT_ENOUGH_HITS,
                    nHits, nOmitted, 0);
        }

        ArrayList<Hit> retained = new ArrayList<>();
        ArrayList<Hit> omitted = new ArrayList<>();
        Track fitted;
        int nSeedClusters = 0;
        try {
            for (Hit hit : inputHits) {
                Hit copy = hit.copyForFit();
                if (isLayer(hit, superlayer, layer)) {
                    omitted.add(copy);
                } else {
                    requireUsableHit(copy);
                    retained.add(copy);
                }
            }
            retained.sort(Comparator.comparingDouble(Hit::getRadius));

            // Rebuild using retained hits only. In the conventional eight-layer
            // topology, removal of one layer leaves three complete stereo pairs.
            // A lone partner remains a KF measurement but is not a seed point.
            PreClusterFinder preclusterFinder = new PreClusterFinder();
            preclusterFinder.findPreclusters(retained);
            AHDCClusterFinder clusterFinder = new AHDCClusterFinder();
            clusterFinder.findCluster(preclusterFinder.get_AHDCPreClusters());
            ArrayList<AHDCCluster> clusters = clusterFinder.get_AHDCClusters();
            nSeedClusters = clusters.size();
            if (nSeedClusters < 3) {
                return failure(fitId, trackId, superlayer, layer, SEED_FAILED,
                        nHits, nOmitted, nSeedClusters);
            }
            ArrayList<DocaCluster> docaClusters =
                    DocaClusterRefiner.buildRefinedClusters(clusters);
            if (docaClusters.size() < 3) {
                return failure(fitId, trackId, superlayer, layer, SEED_FAILED,
                        nHits, nOmitted, nSeedClusters);
            }
            HelixFitObject seed = new HelixFitJava()
                    .helix_fit_with_doca_selection(docaClusters, 1, true);
            // The seed's momentum magnitude is positive; field polarity is
            // applied by the propagator, not by reversing the whole momentum.
            seed.set_magfield(Math.abs(magfield));
            double[] initialState = {
                0.0, 0.0, vertexDefined ? vertexZ : seed.get_Z0(),
                seed.get_px(), seed.get_py(), seed.get_pz()
            };
            requireFiniteState(initialState);
            if (!Double.isFinite(magfield) || magfield == 0.0) {
                throw new IllegalArgumentException("nonfinite or zero field");
            }
            fitted = new Track(new TrackCandidate(retained));
            fitted.set_trackId(trackId);
            fitted.setPositionAndMomentumVec(initialState);
        } catch (RuntimeException exception) {
            return failure(fitId, trackId, superlayer, layer, SEED_FAILED,
                    nHits, nOmitted, nSeedClusters);
        }

        try {
            fitted.setBeamlineHit(copyExternal(nominal.getBeamlineHit()));
            ArrayList<RadialKFHit> externalHits = new ArrayList<>();
            for (RadialKFHit hit : nominal.getATOFHits()) {
                externalHits.add(copyExternal(hit));
            }
            fitted.setATOFHits(externalHits);
            runFit(fitted, magfield);
        } catch (Exception exception) {
            return failure(fitId, trackId, superlayer, layer, FIT_FAILED,
                    nHits, nOmitted, nSeedClusters);
        }

        try {
            List<Residual> residuals = new ArrayList<>(omitted.size());
            for (Hit hit : omitted) {
                requireProbeHit(hit);
                // Restart from the same final fitted state for every probe.
                // No omitted hit can change a subsequent probe's trajectory.
                KFitter probe = newFitter(state(fitted),
                        fitted.getErrorCovarianceMatrix(), magfield);
                probe.predict(hit, true);
                requireFiniteState(probe.getStateEstimationVector().toArray());
                requireCovariance(probe.getErrorCovarianceMatrix());
                RealVector projected = probe.getStateEstimationVector();
                double predictedDoca = hit.distance(new Point3D(
                        projected.getEntry(0), projected.getEntry(1),
                        projected.getEntry(2)));
                double residual = probe.residual(hit);
                if (!Double.isFinite(predictedDoca) || predictedDoca < 0.0
                        || !Double.isFinite(residual)) {
                    throw new IllegalStateException("invalid omitted prediction");
                }
                residuals.add(new Residual(hit.getId(), predictedDoca, residual));
            }
            return new Result(fitId, trackId, superlayer, layer, SUCCESS,
                    nHits, nOmitted, nSeedClusters, fitted, residuals);
        } catch (Exception exception) {
            return failure(fitId, trackId, superlayer, layer, PREDICTION_FAILED,
                    nHits, nOmitted, nSeedClusters);
        }
    }

    private void runFit(Track fitted, double magfield) throws Exception {
        ArrayList<Hit> hits = fitted.getHits();
        ArrayList<RadialKFHit> atofHits = fitted.getATOFHits();
        requireCovariance(fitted.getErrorCovarianceMatrix());
        KFitter fitter = newFitter(state(fitted),
                fitted.getErrorCovarianceMatrix(), magfield);

        // Same native forward/backward measurement sequence, with only the
        // retained AHDC hits and fixed external constraints. There is deliberately
        // no nominal-residual-based cleaning or nominal fitted-state restart.
        for (int iteration = 0; iteration < iterations; iteration++) {
            for (Hit hit : hits) {
                fitter.predict(hit, true);
                fitter.correct(hit);
            }
            if (!atofHits.isEmpty()) {
                for (RadialKFHit hit : atofHits) {
                    fitter.predict(hit, true);
                    fitter.correct(hit);
                }
                for (int index = atofHits.size() - 2; index >= 0; index--) {
                    fitter.predict(atofHits.get(index), false);
                    fitter.correct(atofHits.get(index));
                }
                fitter.predict(hits.getLast(), false);
                fitter.correct(hits.getLast());
            }
            for (int index = hits.size() - 2; index >= 0; index--) {
                fitter.predict(hits.get(index), false);
                fitter.correct(hits.get(index));
            }
            fitter.predict(fitted.getBeamlineHit(), false);
            fitter.correct(fitted.getBeamlineHit());
            requireFiniteState(fitter.getStateEstimationVector().toArray());
            requireCovariance(fitter.getErrorCovarianceMatrix());
        }

        fitted.setPositionAndMomentumVec(fitter.getStateEstimationVector().toArray());
        fitted.setErrorCovarianceMatrix(fitter.getErrorCovarianceMatrix());

        KFitter postFit = newFitter(state(fitted),
                fitted.getErrorCovarianceMatrix(), magfield);
        double sumResiduals = 0.0;
        double chi2 = 0.0;
        for (Hit hit : hits) {
            postFit.predict(hit, true);
            requireFiniteState(postFit.getStateEstimationVector().toArray());
            double residual = postFit.residual(hit);
            double variance = hit.getMeasurementNoiseMatrix().getEntry(0, 0);
            if (!Double.isFinite(residual) || !Double.isFinite(variance)
                    || variance <= 0.0) {
                throw new IllegalStateException("invalid retained residual");
            }
            hit.setResidual(residual);
            // This private diagnostic Track is not substituted into nominal
            // banks; its DOCA-minus-distance residual uses the native sign.
            sumResiduals += residual;
            chi2 += residual * residual / variance;
        }
        Stepper finalStepper = postFit.getStepper();
        double reducedChi2 = chi2 / (hits.size() - 3);
        if (!Double.isFinite(sumResiduals) || !Double.isFinite(reducedChi2)
                || !Double.isFinite(finalStepper.sTot)
                || !Double.isFinite(finalStepper.p()) || finalStepper.p() <= 0.0) {
            throw new IllegalStateException("invalid fit summary");
        }
        fitted.set_sum_residuals(sumResiduals);
        fitted.set_chi2(reducedChi2);
        fitted.set_path(finalStepper.sTot);
        fitted.set_p_drift(finalStepper.p());
    }

    private KFitter newFitter(double[] initialState, RealMatrix covariance,
                             double magfield) {
        double[] field = {0.0, 0.0, magfield / 10.0 * 0.001};
        return new KFitter(new ArrayRealVector(initialState), covariance,
                new Propagator(new RungeKutta4(particle, 6, field), true),
                MaterialMap.generateMaterials());
    }

    private static RadialKFHit copyExternal(RadialKFHit original) {
        Objects.requireNonNull(original, "beam/ATOF measurement");
        RealVector values = original.getMeasurementVector();
        if (values.getDimension() != 3) {
            throw new IllegalArgumentException("external measurement dimension");
        }
        for (double value : values.toArray()) {
            if (!Double.isFinite(value)) {
                throw new IllegalArgumentException("nonfinite external measurement");
            }
        }
        RealMatrix covariance = original.getMeasurementNoiseMatrix();
        requireCovariance(covariance);
        RadialKFHit copy = new RadialKFHit(
                values.getEntry(0) * Math.cos(values.getEntry(1)),
                values.getEntry(0) * Math.sin(values.getEntry(1)),
                values.getEntry(2));
        copy.setMeasurementNoise(covariance.copy());
        return copy;
    }

    private static void requireUsableHit(Hit hit) {
        requireProbeHit(hit);
        if (!Double.isFinite(hit.getRawADC()) || !Double.isFinite(hit.getTime())) {
            throw new IllegalArgumentException("invalid AHDC measurement");
        }
        requireCovariance(hit.getMeasurementNoiseMatrix());
    }

    private static void requireProbeHit(Hit hit) {
        if (hit.getLine() == null || !Double.isFinite(hit.getLine().length())
                || hit.getLine().length() <= 0.0
                || !Double.isFinite(hit.getRadius()) || hit.getRadius() <= 0.0
                || !Double.isFinite(hit.getDoca())) {
            throw new IllegalArgumentException("invalid AHDC hit");
        }
    }

    private static void requireFiniteState(double[] state) {
        if (state.length != 6) {
            throw new IllegalArgumentException("state dimension");
        }
        for (double value : state) {
            if (!Double.isFinite(value)) {
                throw new IllegalStateException("nonfinite fitted state");
            }
        }
        double momentum = Math.hypot(Math.hypot(state[3], state[4]), state[5]);
        if (!Double.isFinite(momentum) || momentum <= 0.0) {
            throw new IllegalStateException("nonpositive fitted momentum");
        }
    }

    private static void requireCovariance(RealMatrix covariance) {
        Objects.requireNonNull(covariance, "covariance");
        if (!covariance.isSquare() || covariance.getRowDimension() == 0) {
            throw new IllegalArgumentException("covariance dimension");
        }
        for (double[] row : covariance.getData()) {
            for (double value : row) {
                if (!Double.isFinite(value)) {
                    throw new IllegalStateException("nonfinite covariance");
                }
            }
        }
        // Positive definite, finite and symmetric; never silently repair a
        // failed covariance or pass a partly updated native fit as successful.
        new CholeskyDecomposition(covariance, 1.0e-8, 1.0e-18);
    }

    private static double[] state(Track track) {
        return new double[] {track.get_X0(), track.get_Y0(), track.get_Z0(),
            track.get_px(), track.get_py(), track.get_pz()};
    }

    private static boolean isLayer(Hit hit, int superlayer, int layer) {
        return hit.getSuperLayerId() == superlayer && hit.getLayerId() == layer;
    }

    private static Result failure(int fitId, int trackId, int superlayer, int layer,
                                  int status, int nHits, int nOmitted,
                                  int nSeedClusters) {
        return new Result(fitId, trackId, superlayer, layer, status, nHits,
                nOmitted, nSeedClusters, null, List.of());
    }
}
