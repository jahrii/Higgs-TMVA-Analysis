#include <iostream>

#include <TFile.h>
#include <TTree.h>

#include <TMVA/Factory.h>
#include <TMVA/DataLoader.h>
#include <TMVA/Tools.h>

using namespace std;


int main()
{

    TMVA::Tools::Instance();


    TFile *input =
    TFile::Open(
        "analysis.root"
    );


    TTree *signal =
    (TTree*)input->Get("TreeS");


    TFile *fb =
    TFile::Open(
        "background_fixed.root"
    );


    TTree *background =
    (TTree*)fb->Get("TreeB");



    TFile *output =
    new TFile(
        "TMVA_BDT_output.root",
        "RECREATE"
    );



    TMVA::Factory factory(
        "TMVAClassification",
        output,
        "!V:!Silent:Color:AnalysisType=Classification"
    );



    TMVA::DataLoader loader(
        "dataset"
    );



    // Variables used for classification

   loader.AddVariable("mass",'D');
loader.AddVariable("m_rec",'D');
loader.AddVariable("sum_E",'D');
loader.AddVariable("sum_PT",'D');
loader.AddVariable("cos_theta",'D'); 
loader.AddVariable("jet_E");
loader.AddVariable("smeared_jet_E");

    loader.AddSignalTree(
        signal,
        1.0
    );


    loader.AddBackgroundTree(
        background,
        1.0
    );



    loader.PrepareTrainingAndTestTree(
        "",
        "",
        "nTrain_Signal=700:"
        "nTrain_Background=700:"
        "nTest_Signal=300:"
        "nTest_Background=300:"
        ":SplitMode=Random"
    );



    factory.BookMethod(
        &loader,
        TMVA::Types::kBDT,
        "BDT",
        "!H:"
        "!V:"
        "NTrees=200:"
        "MaxDepth=3:"
        "BoostType=AdaBoost:"
        "AdaBoostBeta=0.5"
    );



    factory.TrainAllMethods();

    factory.TestAllMethods();

    factory.EvaluateAllMethods();



    output->Close();


    cout<<"TMVA training finished"<<endl;


    return 0;

}
