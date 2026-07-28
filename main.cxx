/**
 * X17 First Analysis Processor
 * @author Erik Wrightson
 * @version 07.27.2026
 * @creation 07.27.2026
 */

#include <iostream>
#include <string.h>
#include <getopt.h>
#include <sys/stat.h>
#include <unistd.h>
#include <fstream>
#include <filesystem>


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

#include "includes/ShowerAna.h"
#include "includes/Utils.h"
//#include "includes/Physics_Utils.h"

using namespace std;
namespace fs = std::filesystem;

/**
 * The main function that launches the trigger analysis.
 *
 * @param argc - the number of input arguments
 * @param argv - an array of the different arguments as an array of char* (strings).
 */
int main (int argc, char **argv){

    string fileName;
    string fileName_raw;
    string fileListFileName;

    bool list = false;

    fs::path outputDirectory = fs::path("/work") / "hallb" / "prad" / "wrightso" / "x17_firstanalyzer" / "outfiles";
    TString fn = "default";
    Int_t rN = 0;

    fs::path inputPath = fs::path("/volatile") / "hallb" / "prad" / "x17_replay"/ "";

	if (argc<2) {
		cout<<"ERR: Incorrect Arguments: " <<endl;
        Utils::printUsage(argv[0]);
		
		return -1;
	}
    

    // ── Parse command-line ───────────────────────────────────────────────
    int opt;
    while ((opt = getopt(argc, argv, "r:w:L:o:b:h")) != -1) {
        switch (opt) {
            case 'f': fileName = optarg; break;
            case 'w': fileName_raw = optarg; break;
            case 'L': list = true; fileListFileName = optarg; break;
            case 'b': rN = stoi(optarg); break;
            case 'o': fn = optarg; break;
            case 'h':
            default: Utils::printUsage(argv[0]); return (opt == 'h') ? 0 : -2;
        }
    }

    if(rN == 0){
        rN = Utils::extractFirstInt(fileName);
    }
    else{
        outputDirectory = outputDirectory / to_string(rN);
        if(!fs::exists(outputDirectory)){fs::create_directories(outputDirectory);}
    }

    struct stat buffer;   
    bool existOne = (stat(fileName.c_str(), &buffer) == 0);
    bool existRaw = (stat(fileName_raw.c_str(), &buffer) == 0);
    bool existList = (stat(fileListFileName.c_str(), &buffer) == 0);

    if(!existOne || !existRaw){
        cerr<<"A single valid input file or a filelist txt file was not provided for both the raw and reconstructed files.\n";
        return -3;
    }

    vector<TString> fileNameVec;
    vector<TString> fileNameVec_raw;
    if(list){//existList){
        fileNameVec = Utils::processFileList(fileName);
        fileNameVec_raw = Utils::processFileList(fileName_raw);
    }
    if(!list){
        fileNameVec.push_back((TString) fileName);
        fileNameVec_raw.push_back((TString) fileName_raw);
    }

    TChain* fChain = Utils::makeChain(fileNameVec, "recon");
    TChain* fChain_raw = Utils::makeChain(fileNameVec_raw, "raw");

    ShowerAna sh = ShowerAna(fChain, fChain_raw, rN);

    sh.search_events();
    sh.save_histos(fn + ".root");
    sh.delete_histos();

    return 0;
}