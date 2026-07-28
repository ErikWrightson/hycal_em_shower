/**
 * Header file for ShowerAna class that is used for finding the characteristic electromagnetic shower for each crystal in HyCal.
 *
 * @author Erik Wrightson <wrightso@jlab.org>
 * @version 07.27.2026
 * @creation 07.27.2026
 */

#ifndef ShowerAna_H
#define ShowerAna_H

//ROOT Includes that may be handy to have.
#include <TROOT.h>
#include <TChain.h>
#include <TFile.h>
#include <TStyle.h>
#include <TCanvas.h>
#include <TObject.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TTree.h>
#include <TLeaf.h>
#include <TFitResult.h>
#include <TH1.h>
#include <TH1F.h>
#include <TH2.h>
#include <TF1.h>
#include <TLegend.h>
#include <TMath.h>
#include <TColor.h>
#include <TString.h>
//Needed for reading in vector types from root files.
#include <TInterpreter.h>
#include <TPrincipal.h>
#include <TVectorD.h>
#include <Math/GenVector/PxPyPzE4D.h>
#include <Math/Vector4D.h>
#include "ROOT/TThreadedObject.hxx"
//#include "Physics_Utils.h"
#include "Utils.h"

//Generally useful includes
#include <iostream>
#include <fstream>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <map>

#include <iomanip>

using namespace std;
//using namespace Physics_Utils;

class ShowerAna{

    public:
        TChain* chain_raw;
        TChain* chain_recon;

        static constexpr Double_t sigma_E = 5.0; // the sigma level of the energy cuts.

        static constexpr Int_t  MAX_CLUSTERS = 10000;      //Maximum number of clusters.
        static constexpr Int_t  MAX_HC_CH = 2000;          //Maximum number of HyCal channels.
        static constexpr Int_t  MAX_HC_SAMP = 100;         //Maximum number of HyCal Samples per Channel.
        static constexpr Int_t  MAX_HC_PEAKS = 100;         //Maximum number of HyCal per Channel peaks.
        static constexpr Int_t  MAX_GEMS = 4;              //Maximum number of GEMs.

        static constexpr Int_t MAX_VTP_CLUSTERS = 100;    //Maximum Number of clusters found by the VTP for the online clustering trigger.

        //Raw tree variables
        UInt_t eventNum_r;
        UChar_t trigType_r;
        UInt_t trigger_bits_r;
        Long64_t timestamp_r;

        //--Raw HyCal Variables--
        Int_t hc_nch_r;
        UShort_t modId_r[MAX_HC_CH];
        UChar_t modType_r[MAX_HC_CH];
        UChar_t hc_NSamps[MAX_HC_CH];
        UShort_t hc_Samps[MAX_HC_CH][MAX_HC_SAMP];
        Float_t gain_factor[MAX_HC_CH];

        //--Raw HyCal Waveform Variables--
        Float_t hc_pedMean[MAX_HC_CH];
        Float_t hc_pedRMS[MAX_HC_CH];
        UChar_t hc_pedNUsed[MAX_HC_CH];
        UChar_t ped_quality[MAX_HC_CH];
        Float_t ped_slope[MAX_HC_CH];
        UChar_t hc_nPeaks[MAX_HC_CH];
        Float_t hc_pHeight[MAX_HC_CH][MAX_HC_PEAKS];
        Float_t hc_pTime[MAX_HC_CH][MAX_HC_PEAKS];
        Float_t hc_pInt[MAX_HC_CH][MAX_HC_PEAKS];
        UChar_t hc_pQual[MAX_HC_CH][MAX_HC_PEAKS];

        //--Raw HyCal DAQ Waveform Variables--
        UChar_t hc_nPeaks_daq[MAX_HC_CH];
        Float_t hc_pVp_daq[MAX_HC_CH][MAX_HC_PEAKS];
        Float_t hc_pInt_daq[MAX_HC_CH][MAX_HC_PEAKS];
        Float_t hc_pTime_daq[MAX_HC_CH][MAX_HC_PEAKS];
        Int_t hc_pCross_daq[MAX_HC_CH][MAX_HC_PEAKS];
        Int_t hc_pPos_daq[MAX_HC_CH][MAX_HC_PEAKS];
        Int_t hc_pCor_daq[MAX_HC_CH][MAX_HC_PEAKS];
        Int_t hc_pFine_daq[MAX_HC_CH][MAX_HC_PEAKS];
        UChar_t hc_pQual_daq[MAX_HC_CH][MAX_HC_PEAKS];

        //Locations to store the event data
        UInt_t eventNum;
        UChar_t trigType;
        UInt_t trigger_bits;
        Long64_t time;
        vector<unsigned int> sspRawBuf;
        vector<unsigned int>* sspRawPtr;

        //Vectors containing the vtp bank information from the clustering triggers.
        vector<unsigned int> vtp_roc_tagsBuf;
        vector<unsigned int>* vtp_roc_tagsPtr;

        vector<unsigned int> vtp_nwordsBuf;
        vector<unsigned int>* vtp_nwordsPtr;
        
        vector<unsigned int> vtp_wordsBuf;
        vector<unsigned int>* vtp_wordsPtr;

        //Decoded VTP cluster information
        Int_t vtp_cl_n;
        UShort_t vtp_cl_time[MAX_VTP_CLUSTERS];
        UShort_t vtp_cl_E[MAX_VTP_CLUSTERS];
        UShort_t vtp_cl_center[MAX_VTP_CLUSTERS];
        UChar_t vtp_cl_nblocks[MAX_VTP_CLUSTERS];

        //---------------------------------------------------------------
        //----RECON Tree Branch Variables----
        //---------------------------------------------------------------
        Int_t nClust;
        Float_t cl_x[MAX_CLUSTERS];
        Float_t cl_y[MAX_CLUSTERS];
        Float_t cl_z[MAX_CLUSTERS];
        Float_t cl_E[MAX_CLUSTERS];
        UChar_t cl_nblocks[MAX_CLUSTERS];
        UShort_t cl_center[MAX_CLUSTERS];
        Float_t cl_time[MAX_CLUSTERS];
        UInt_t cl_flag[MAX_CLUSTERS];

        //GEM Matching Information - Useful for event selection for trigger function on specific event types.
        UInt_t match_flag[MAX_CLUSTERS];
        Float_t mgx[MAX_CLUSTERS][MAX_GEMS];
        Float_t mgy[MAX_CLUSTERS][MAX_GEMS];
        Float_t mgz[MAX_CLUSTERS][MAX_GEMS];

        //GEM Quick two layer match
        Float_t matchGEMx[MAX_CLUSTERS][2];
        Float_t matchGEMy[MAX_CLUSTERS][2];
        Float_t matchGEMz[MAX_CLUSTERS][2];

        ShowerAna(TChain* raw, TChain* recon, Int_t rN);
        void search_events();
        void save_histos(TString rootFile);
        void delete_histos();

    private:

        Int_t runNum;
        Double_t Ebeam;
        Long64_t entries;
        Long64_t curRawEntry;

        TH1F* h_PercentCenter;

        void setup_histos();

};

#endif