package org.jlab.rec.ahdc.Banks;

import org.jlab.io.base.DataBank;
import org.jlab.io.base.DataEvent;
import org.jlab.jnp.hipo4.data.DataType;
import org.jlab.rec.alert.AI.InterCluster;
import org.jlab.rec.alert.AI.TrackPrediction;
import org.jlab.rec.ahdc.AHDCCluster.AHDCCluster;
import org.jlab.rec.ahdc.DocaCluster.DocaCluster;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.ahdc.KalmanFilter.LeaveOneLayerOutFitter;
import org.jlab.rec.ahdc.KalmanFilter.Stepper;
import org.jlab.rec.ahdc.PreCluster.PreCluster;
import org.jlab.rec.alert.Track.Track;

import java.util.ArrayList;
import java.util.List;

public class RecoBankWriter {

	public DataBank fillAHDCHitsBank(DataEvent event, ArrayList<Hit> hitList) {
		if (hitList == null || hitList.size() == 0) return null;

		DataBank bank = event.createBank("AHDC::hits", hitList.size());
		// A fully legacy dictionary remains supported. If any diagnostic field
		// is advertised, require the complete typed extension before writing:
		// HIPO setters can otherwise silently leave zero values on type mismatch.
		boolean hasLeaveOutFields = hasValidLeaveOutHitFields(bank);

		for (int i = 0; i < hitList.size(); i++) {

			bank.setShort("id", i, (short) hitList.get(i).getId());
			bank.setByte("layer", i, (byte) hitList.get(i).getLayerId());
			bank.setByte("superlayer", i, (byte) hitList.get(i).getSuperLayerId());
			bank.setInt("wire", i, hitList.get(i).getWireId());
			bank.setDouble("doca", i, hitList.get(i).getDoca());
			bank.setDouble("residual", i, hitList.get(i).getResidual());
			bank.setDouble("residual_LR", i, hitList.get(i).getResidual_LR());
			bank.setDouble("time", i, hitList.get(i).getTime());
			bank.setInt("adc", i, (int) hitList.get(i).getADC());
			bank.setDouble("timeOverThreshold", i, hitList.get(i).getToT());
			bank.setInt("trackid", i, hitList.get(i).getTrackId());
			if (hasLeaveOutFields) {
				bank.setDouble("residual_loo", i, hitList.get(i).getResidualLoo());
				bank.setDouble("doca_loo", i, hitList.get(i).getDocaLoo());
				bank.setInt("loo_fitid", i, hitList.get(i).getLooFitId());
				bank.setByte("loo_status", i, (byte) hitList.get(i).getLooStatus());
			}
		}

		return bank;
	}

	/**
	 * Write diagnostic fit variants separately from the ordinary physical-track
	 * bank. Failed variants retain their identity and counts, with unavailable
	 * fitted quantities written as NaN rather than a plausible zero.
	 */
	public DataBank fillAHDCKFLeaveOutBank(DataEvent event,
			List<LeaveOneLayerOutFitter.Result> results) {
		if (results == null || results.isEmpty()) return null;
		DataBank bank = event.createBank("AHDC::kftrack_loo", results.size());
		requireFields(bank, "AHDC::kftrack_loo", DataType.INT,
				"fitid", "parenttrackid", "n_hits", "n_omitted", "n_seed_clusters");
		requireFields(bank, "AHDC::kftrack_loo", DataType.BYTE,
				"superlayer", "layer", "status", "atof_match");
		requireFields(bank, "AHDC::kftrack_loo", DataType.DOUBLE,
				"x", "y", "z", "px", "py", "pz", "chi2", "sum_residuals");
		for (int row = 0; row < results.size(); row++) {
			LeaveOneLayerOutFitter.Result result = results.get(row);
			Track track = result.fittedTrack();
			boolean success = result.status() == 1;
			if (success && track == null) {
				throw new IllegalArgumentException("Successful omitted-layer result has no fitted track");
			}
			bank.setInt("fitid", row, result.fitId());
			bank.setInt("parenttrackid", row, result.trackId());
			bank.setByte("superlayer", row, (byte) result.superlayer());
			bank.setByte("layer", row, (byte) result.layer());
			bank.setByte("status", row, (byte) result.status());
			bank.setInt("n_hits", row, result.nHits());
			bank.setInt("n_omitted", row, result.nOmitted());
			bank.setInt("n_seed_clusters", row, result.nSeedClusters());
			bank.setDouble("x", row, success ? track.get_X0() : Double.NaN);
			bank.setDouble("y", row, success ? track.get_Y0() : Double.NaN);
			bank.setDouble("z", row, success ? track.get_Z0() : Double.NaN);
			bank.setDouble("px", row, success ? track.get_px() : Double.NaN);
			bank.setDouble("py", row, success ? track.get_py() : Double.NaN);
			bank.setDouble("pz", row, success ? track.get_pz() : Double.NaN);
			bank.setDouble("chi2", row, success ? track.get_chi2() : Double.NaN);
			bank.setDouble("sum_residuals", row, success ? track.get_sum_residuals() : Double.NaN);
			bank.setByte("atof_match", row,
					(byte) (success ? (track.getATOFHits().isEmpty() ? 0 : 1) : -1));
		}
		return bank;
	}

	private static boolean hasValidLeaveOutHitFields(DataBank bank) {
		if (bank == null) throw new IllegalStateException("Missing AHDC::hits bank");
		boolean anyField = false;
		for (String field : new String[]{"residual_loo", "doca_loo", "loo_fitid", "loo_status"}) {
			anyField |= bank.getDescriptor().hasEntry(field);
		}
		if (!anyField) return false;
		requireFields(bank, "AHDC::hits", DataType.DOUBLE, "residual_loo", "doca_loo");
		requireFields(bank, "AHDC::hits", DataType.INT, "loo_fitid");
		requireFields(bank, "AHDC::hits", DataType.BYTE, "loo_status");
		return true;
	}

	private static void requireFields(DataBank bank, String bankName,
			DataType type, String... fields) {
		if (bank == null) throw new IllegalStateException("Missing diagnostic bank: " + bankName);
		for (String field : fields) {
			if (!bank.getDescriptor().hasEntry(field)
					|| bank.getDescriptor().getProperty("type", field) != type.getType()) {
				throw new IllegalStateException("Missing or incorrectly typed diagnostic field "
						+ bankName + "." + field
						+ "; use the matching modified etc/bankdefs/hipo4/alert.json");
			}
		}
	}

	public DataBank fillPreClustersBank(DataEvent event, ArrayList<PreCluster> preClusters) {
		if (preClusters == null || preClusters.size() == 0) return null;

		DataBank bank = event.createBank("AHDC::preclusters", preClusters.size());

		for (int i = 0; i < preClusters.size(); i++) {
			bank.setFloat("x", i, (float) preClusters.get(i).get_X());
			bank.setFloat("y", i, (float) preClusters.get(i).get_Y());
		}

		return bank;
	}

	public DataBank fillClustersBank(DataEvent event, ArrayList<AHDCCluster> clusters) {
		if (clusters == null || clusters.size() == 0) return null;

		DataBank bank = event.createBank("AHDC::clusters", clusters.size());

		for (int i = 0; i < clusters.size(); i++) {
			bank.setFloat("x", i, (float) clusters.get(i).get_X());
			bank.setFloat("y", i, (float) clusters.get(i).get_Y());
			bank.setFloat("z", i, (float) clusters.get(i).get_Z());
		}

		return bank;
	}


	public DataBank fillAHDCMCTrackBank(DataEvent event) {

		DataBank particle = event.getBank("MC::Particle");
		double   x_mc     = particle.getFloat("vx", 0);
		double   y_mc     = particle.getFloat("vy", 0);
		double   z_mc     = particle.getFloat("vz", 0);
		double   px_mc    = particle.getFloat("px", 0) * 1000;
		double   py_mc    = particle.getFloat("py", 0) * 1000;
		double   pz_mc    = particle.getFloat("pz", 0) * 1000;

		int      row  = 0;
		DataBank bank = event.createBank("AHDC::mc", row + 1);
		bank.setFloat("x", row, (float) x_mc);
		bank.setFloat("y", row, (float) y_mc);
		bank.setFloat("z", row, (float) z_mc);
		bank.setFloat("px", row, (float) px_mc);
		bank.setFloat("py", row, (float) py_mc);
		bank.setFloat("pz", row, (float) pz_mc);

		return bank;
	}

	public DataBank fillAHDCTrackBank(DataEvent event, ArrayList<Track> tracks) {

		DataBank bank = event.createBank("AHDC::track", tracks.size());

		int row = 0;

		for (Track track : tracks) {
			if (track == null) continue;
			double x  = track.get_X0();
			double y  = track.get_Y0();
			double z  = track.get_Z0();
			double px = track.get_px();
			double py = track.get_py();
			double pz = track.get_pz();

			bank.setInt("trackid", row, (int) track.get_trackId());
			bank.setFloat("x", row, (float) x);
			bank.setFloat("y", row, (float) y);
			bank.setFloat("z", row, (float) z);
			bank.setFloat("px", row, (float) px);
			bank.setFloat("py", row, (float) py);
			bank.setFloat("pz", row, (float) pz);
			bank.setInt("n_hits", row, (int) track.get_n_hits());
			bank.setInt("sum_adc", row, (int) track.get_sum_adc());
			bank.setFloat("path", row, (float) track.get_path());
			bank.setFloat("dEdx", row, (float) track.get_dEdx());
			bank.setFloat("p_drift", row, (float) track.get_p_drift());
			bank.setFloat("chi2", row, (float) track.get_chi2());
			bank.setFloat("sum_residuals", row, (float) track.get_sum_residuals());
			row++;
		}

		return bank;
	}

	/// Here the relavant informations of the tracks are filled in the Kalman Filter
	public DataBank fillAHDCKFTrackBank(DataEvent event, ArrayList<Track> tracks) {

		DataBank bank = event.createBank("AHDC::kftrack", tracks.size());

		int row = 0;

		for (Track track : tracks) {
			if (track == null) continue;
			double x  = track.get_X0();
			double y  = track.get_Y0();
			double z  = track.get_Z0();
			double px = track.get_px();
			double py = track.get_py();
			double pz = track.get_pz();

			bank.setInt("trackid", row, (int) track.get_trackId());
			bank.setFloat("x", row, (float) x);
			bank.setFloat("y", row, (float) y);
			bank.setFloat("z", row, (float) z);
			bank.setFloat("px", row, (float) px);
			bank.setFloat("py", row, (float) py);
			bank.setFloat("pz", row, (float) pz);
			bank.setInt("n_hits", row, (int) track.get_n_hits());
			bank.setInt("sum_adc", row, (int) track.get_sum_adc());
			bank.setFloat("path", row, (float) track.get_path());
			bank.setFloat("dEdx", row, (float) track.get_dEdx());
			bank.setFloat("p_drift", row, (float) track.get_p_drift());
			bank.setFloat("chi2", row, (float) track.get_chi2());
			bank.setFloat("sum_residuals", row, (float) track.get_sum_residuals());

			// track projection on ATOF surface S1
			Stepper stepper_s1 = track.get_ATOF_S1_stepper();
			if (stepper_s1 != null) {
				bank.setFloat("atof_s1_x", row, (float) stepper_s1.y[0]);
				bank.setFloat("atof_s1_y", row, (float) stepper_s1.y[1]);
				bank.setFloat("atof_s1_z", row, (float) stepper_s1.y[2]);
				bank.setFloat("atof_s1_path", row, (float) stepper_s1.sTot);
				bank.setFloat("atof_s1_p", row, (float) stepper_s1.p());
			} else if (track.getDriftFitStatus() < 0 || track.getAtofProjectionStatus() < 0) {
				bank.setFloat("atof_s1_x", row, Float.NaN);
				bank.setFloat("atof_s1_y", row, Float.NaN);
				bank.setFloat("atof_s1_z", row, Float.NaN);
				bank.setFloat("atof_s1_path", row, Float.NaN);
				bank.setFloat("atof_s1_p", row, Float.NaN);
			}
			
			// track projection on ATOF surface S2
			Stepper stepper_s2 = track.get_ATOF_S2_stepper();
			if (stepper_s2 != null) {
				bank.setFloat("atof_s2_x", row, (float) stepper_s2.y[0]);
				bank.setFloat("atof_s2_y", row, (float) stepper_s2.y[1]);
				bank.setFloat("atof_s2_z", row, (float) stepper_s2.y[2]);
				bank.setFloat("atof_s2_path", row, (float) stepper_s2.sTot);
				bank.setFloat("atof_s2_p", row, (float) stepper_s2.p());
			} else if (track.getDriftFitStatus() < 0 || track.getAtofProjectionStatus() < 0) {
				bank.setFloat("atof_s2_x", row, Float.NaN);
				bank.setFloat("atof_s2_y", row, Float.NaN);
				bank.setFloat("atof_s2_z", row, Float.NaN);
				bank.setFloat("atof_s2_path", row, Float.NaN);
				bank.setFloat("atof_s2_p", row, Float.NaN);
			}
			
			// track projection on ATOF surface S3
			Stepper stepper_s3 = track.get_ATOF_S3_stepper();
			if (stepper_s3 != null) {
				bank.setFloat("atof_s3_x", row, (float) stepper_s3.y[0]);
				bank.setFloat("atof_s3_y", row, (float) stepper_s3.y[1]);
				bank.setFloat("atof_s3_z", row, (float) stepper_s3.y[2]);
				bank.setFloat("atof_s3_path", row, (float) stepper_s3.sTot);
				bank.setFloat("atof_s3_p", row, (float) stepper_s3.p());
			} else if (track.getDriftFitStatus() < 0 || track.getAtofProjectionStatus() < 0) {
				bank.setFloat("atof_s3_x", row, Float.NaN);
				bank.setFloat("atof_s3_y", row, Float.NaN);
				bank.setFloat("atof_s3_z", row, Float.NaN);
				bank.setFloat("atof_s3_path", row, Float.NaN);
				bank.setFloat("atof_s3_p", row, Float.NaN);
			}
			
			bank.setInt("atof_region", row, track.get_ATOF_region());
			bank.setByte("atof_match", row, (byte) ((track.getATOFHits().size() > 0) ? 1 : 0));

			row++;
		}

		return bank;
	}

	public DataBank fillAIPrediction(DataEvent event, ArrayList<TrackPrediction> predictions) {

		DataBank bank = event.createBank("AHDC::ai:prediction", predictions.size());

		int row = 0;

		for (TrackPrediction track : predictions) {
			bank.setFloat("x1", row, (float) track.getSuperpreclusters().get(0).getX());
			bank.setFloat("y1", row, (float) track.getSuperpreclusters().get(0).getY());
			bank.setFloat("x2", row, (float) track.getSuperpreclusters().get(1).getX());
			bank.setFloat("y2", row, (float) track.getSuperpreclusters().get(1).getY());
			bank.setFloat("x3", row, (float) track.getSuperpreclusters().get(2).getX());
			bank.setFloat("y3", row, (float) track.getSuperpreclusters().get(2).getY());
			bank.setFloat("x4", row, (float) track.getSuperpreclusters().get(3).getX());
			bank.setFloat("y4", row, (float) track.getSuperpreclusters().get(3).getY());
			bank.setFloat("x5", row, (float) track.getSuperpreclusters().get(4).getX());
			bank.setFloat("y5", row, (float) track.getSuperpreclusters().get(4).getY());

			bank.setFloat("pred", row, track.getPrediction());
			row++;
		}

		return bank;
	}

	public DataBank fillInterClusterBank(DataEvent event, ArrayList<InterCluster> interClusters) {

		int nInterClusters = interClusters.size();
		DataBank bank = event.createBank("AHDC::interclusters", nInterClusters);

		int row = 0;

		for (InterCluster interCluster : interClusters) {
			bank.setInt("trackid", row, (int) interCluster.getTrackId());
			bank.setFloat("x", row, (float) interCluster.getX());
			bank.setFloat("y", row, (float) interCluster.getY());
			row++;
		}

		return bank;
	}

	public DataBank fillAHDCDocaClustersBank(DataEvent event, ArrayList<DocaCluster> docaclusters) {

        if (docaclusters == null || docaclusters.size() == 0) return null;

		DataBank bank = event.createBank("AHDC::docaclusters", docaclusters.size());

		for (int i = 0; i < docaclusters.size(); i++) {
			bank.setFloat("x", i, (float) docaclusters.get(i).get_X());
			bank.setFloat("y", i, (float) docaclusters.get(i).get_Y());
			bank.setFloat("z", i, (float) docaclusters.get(i).get_Z());
			bank.setFloat("weight", i, (float) docaclusters.get(i).get_Weight());
			bank.setInt("pattern", i, (int) docaclusters.get(i).get_Pattern());
			bank.setInt("idx", i, (int) docaclusters.get(i).get_ClusterIndex());			
		}

        return bank;
    }
}
