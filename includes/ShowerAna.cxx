/**
 * Contains functions for a class object that finds the 
 * 
 * @author Erik Wrightson <wrightso@jlab.org>
 * @version 07.27.2026
 * @creation 07.27.2026
 */
#include "ShowerAna.h"

ShowerAna::ShowerAna(TChain* raw, TChain* recon, Int_t rN){
    runNum = rN;
    Ebeam = 2239.51;

    chain_raw = (TChain*) raw;
    chain_recon = (TChain*) recon;

    chain_raw->SetMakeClass(1);
    chain_recon->SetMakeClass(1);

    //Get the amount of entries from each file to limit looping through them.
	entries = chain_recon->GetEntries();

    //Raw tree variables
    chain_raw->SetBranchAddress("event_num",    &eventNum_r);
    chain_raw->SetBranchAddress("trigger_type", &trigType_r);
    chain_raw->SetBranchAddress("trigger_bits", &trigger_bits_r);
    chain_raw->SetBranchAddress("timestamp",    &timestamp_r);
    chain_raw->SetBranchAddress("ssp_raw",      &sspRawPtr);

    //--Raw HyCal Variables--
    chain_raw->SetBranchAddress("hycal.nch",         &hc_nch_r);
    chain_raw->SetBranchAddress("hycal.mdoule_id",   modId_r);
    chain_raw->SetBranchAddress("hycal.module_type", modType_r);
    chain_raw->SetBranchAddress("hycal.nsamples",    hc_NSamps);
    chain_raw->SetBranchAddress("hycal.samples",     hc_Samps);
    chain_raw->SetBranchAddress("hycal.gain_factor", gain_factor);

    //--Raw HyCal Waveform Variables--
    chain_raw->SetBranchAddress("hycal.ped_mean",      hc_pedMean);
    chain_raw->SetBranchAddress("hycal.ped_rms",       hc_pedRMS);
    chain_raw->SetBranchAddress("hycal.ped_nused",     hc_pedNUsed);
    chain_raw->SetBranchAddress("hycal.ped_quality",   ped_quality);
    chain_raw->SetBranchAddress("hycal.ped_slope",     ped_slope);
    chain_raw->SetBranchAddress("hycal.npeaks",        hc_nPeaks);
    chain_raw->SetBranchAddress("hycal.peak_height",   hc_pHeight);
    chain_raw->SetBranchAddress("hycal.peak_time",     hc_pTime);
    chain_raw->SetBranchAddress("hycal.peak_integral", hc_pInt);
    chain_raw->SetBranchAddress("hycal.peak_qulaity",  hc_pQual);

    //--Raw HyCal DAQ Waveform Variables--
    /*chain_raw->SetBranchAddress("hycal.daq_npeaks",         hc_nPeaks_daq);
    chain_raw->SetBranchAddress("hycal.daq_peak_vp",        hc_pVp_daq);
    chain_raw->SetBranchAddress("hycal.daq_peak_integral",  hc_pInt_daq);
    chain_raw->SetBranchAddress("hycal.daq_peak_time",      hc_pTime_daq);
    chain_raw->SetBranchAddress("hycal.daq_peak_cross",     hc_pCross_daq);
    chain_raw->SetBranchAddress("hycal.daq_peak_pos",       hc_pPos_daq);
    chain_raw->SetBranchAddress("hycal.daq_peak_coarse",    hc_pCor_daq);
    chain_raw->SetBranchAddress("hycal.daq_peak_fine",      hc_pFine_daq);
    chain_raw->SetBranchAddress("hycal.daq_peak_quality",   hc_pQual_daq);*/

    //Reconstructed General Event Data
    chain_recon->SetBranchAddress("event_num",       &eventNum);        //Event Number for this event so it can be matched between raw and reconstructed files.
    chain_recon->SetBranchAddress("trigger_type",    &trigType);        //Trigger type for this event during the reconstruction window.
    chain_recon->SetBranchAddress("trigger_bits",    &trigger_bits);    //Trigger bit word of triggers that happened in the reconstruction window.
    chain_recon->SetBranchAddress("timestamp",       &time);            //Overall timestamp for this event.
    chain_recon->SetBranchAddress("ssp_raw",         &sspRawPtr);       //Raw SSP trigger decision information to be further decoded.
    chain_recon->SetBranchAddress("vtp_roc_tags",    &vtp_roc_tagsPtr); //ROC tag vector for the VTP to be further decoded.
    chain_recon->SetBranchAddress("vtp_nwords",      &vtp_nwordsPtr);   //Number of words in each entry of the VTP words vector to be further decoded.
    chain_recon->SetBranchAddress("vtp_words",       &vtp_wordsPtr);    //Vector of words from the VTP to be further decoded.

    //HyCal Information
    chain_recon->SetBranchAddress("n_clusters", &nClust);
    chain_recon->SetBranchAddress("cl_x",       cl_x);       //Cluster x position
    chain_recon->SetBranchAddress("cl_y",       cl_y);       //Cluster y position
    chain_recon->SetBranchAddress("cl_z",       cl_z);       //Cluster z position
    chain_recon->SetBranchAddress("cl_energy",  cl_E);       //Cluster energy
    chain_recon->SetBranchAddress("cl_nblocks", cl_nblocks); //Number of blocks in the cluster
    chain_recon->SetBranchAddress("cl_center",  cl_center);  //center module id for this cluster
    chain_recon->SetBranchAddress("cl_time",    cl_time);    //time of the seed module for this cluster
    chain_recon->SetBranchAddress("cl_flag",    cl_flag);    //Cluster flags

    /*chain_recon->SetBranchAddress("vtp_cl_n",      &vtp_cl_n);      //Number of clusters found by the vtp for each event.
    chain_recon->SetBranchAddress("vtp_cl_time",   vtp_cl_time);    //Timing for each cluster found by the vtp.
    chain_recon->SetBranchAddress("vtp_cl_energy", vtp_cl_E);       //Cluster energy for each cluster found by the vtp.
    chain_recon->SetBranchAddress("vtp_cl_center", vtp_cl_center);  //Module ID of the seed for each cluster found by the vtp.
    chain_recon->SetBranchAddress("vtp_cl_blocks", vtp_cl_nblocks); //Number of blocks in each cluster found by the vtp.

    chain_recon->SetBranchAddress("matchFlag", match_flag); //Matching Flag bit 0 for GEM0, bit 1 for GEM1 etc.
    chain_recon->SetBranchAddress("mHit_gx", matchGEMx);    //The x-coordinate of the best match found on each GEM plane.
    chain_recon->SetBranchAddress("mHit_gy", matchGEMy);    //The y-coordinate of the best match found on each GEM plane.
    chain_recon->SetBranchAddress("mHit_gz", matchGEMz);    //The z-coordinate of the best match found on each GEM plane.

    chain_recon->SetBranchAddress("matchGEMx",  mgx);       //All x-coordinate matches found for on the GEMs.
    chain_recon->SetBranchAddress("matchGEMy",  mgy);       //All y-coordinate matches found for on the GEMs.
    chain_recon->SetBranchAddress("matchGEMz",  mgz);       //All z-coordinate matches found for on the GEMs.*/

    chain_raw->BuildIndex("event_num");

    setup_histos();

}

/**
 * Search through each event from the reconstructed event tree.
 */
void ShowerAna::search_events(){

    for(Long64_t i = 0; i < entries; i++){
        chain_recon->GetEntry(i);

        Int_t j = 0;
        if(nClust == 1){
            chain_raw->GetEntry(chain_raw->GetEntryWithIndex(eventNum));

            for(Int_t k = 0; k < hc_nch_r; k++){
                if(modId_r[k] == cl_center[j]){
                    h_PercentCenter->Fill((hc_pInt[k][0]*gain_factor[k])/cl_E[j]);
                }
            }
        }
    }
}

/**
 * Sets up the histograms necessary for this analysis.
 */
void ShowerAna::setup_histos(){
    h_PercentCenter = new TH1F("h_PercentCenter", "Percent of Cluster energy in Central Crystal;Percent [%];Counts", 1000, 0, 1.0);
}

/**
 * Save the histograms from this object to a ROOT file.
 *
 * @param rootFile - the full path of where to save these histograms to a ROOT file.
 */
void ShowerAna::save_histos(TString rootFile){

    TObjArray* arr = new TObjArray(0,0);

    (*arr).Add(h_PercentCenter);

    TFile file1(rootFile,"RECREATE");
    (*arr).Write();
	file1.Close();
}

/**
 * Deletes the histograms from this object.
 */
void ShowerAna::delete_histos(){
    delete h_PercentCenter;
}