#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <cmath>
#include <TRandom.h>
#include <TRandom3.h>
#include <TFile.h>
#include <TTree.h>

#include <fastjet/ClusterSequence.hh>

TRandom3 *rng = new TRandom3(0);

using namespace std;
using namespace fastjet;


//======================================
// Particle
//======================================

struct Particle
{
    int id;
    int status;

    double px;
    double py;
    double pz;
    double E;
};


//======================================
// pt
//======================================

double getPT(double px,double py)
{
    return sqrt(px*px+py*py);
}


//======================================
// cos theta
//======================================

double getCosTheta(double px,double py,double pz)
{

    double p =
    sqrt(px*px+py*py+pz*pz);

    if(p==0)
        return 0;

    return pz/p;
}

//======================================
// Recoil mass
// e+e- -> ZH
// Mrec = sqrt((sqrt(s)-EH)^2 - |pH|^2)
//======================================

double recoilMass(double EH,
                  double px,
                  double py,
                  double pz)
{

    const double sqrts = 380.0;


    double p2 =
        px*px +
        py*py +
        pz*pz;


    double m2 =
        (sqrts - EH)*(sqrts - EH)
        - p2;


    if(m2 < 0)
        return 0;


    return sqrt(m2);
}

//======================================
// Convert LHE -> ROOT
//======================================

void convert(string lhefile,
             string rootfile,
             string treename)
{


    ifstream file(lhefile);


    if(!file.is_open())
    {
        cout<<"Cannot open "<<lhefile<<endl;
        return;
    }



    TFile *out =
    new TFile(rootfile.c_str(),"RECREATE");



    TTree *tree =
    new TTree(treename.c_str(),
              "WHIZARD Higgs analysis");



    double mass;
    double m_rec;
    double sum_E;
    double sum_PT;
    double cos_theta;
    double jet_E;
double smeared_jet_E;
double smeared_mass;
double Rj = 0.035;
double G = 0;

    tree->Branch("mass",
                 &mass,
                 "mass/D");


    tree->Branch("m_rec",
                 &m_rec,
                 "m_rec/D");


    tree->Branch("sum_E",
                 &sum_E,
                 "sum_E/D");


    tree->Branch("sum_PT",
                 &sum_PT,
                 "sum_PT/D");


    tree->Branch("cos_theta",
                 &cos_theta,
                 "cos_theta/D");
  tree->Branch("jet_E",
             &jet_E,
             "jet_E/D");

tree->Branch("smeared_jet_E",
             &smeared_jet_E,
             "smeared_jet_E/D");
tree->Branch("smeared_mass",
             &smeared_mass,
             "smeared_mass/D");


    string line;

    int event=0;

bool isSignal = (treename == "TreeS");

    while(getline(file,line))
    {


        if(line=="<event>")
        {

            event++;


            getline(file,line);


            stringstream head(line);


            int npart;

            head>>npart;



            PseudoJet higgs;

	bool foundHiggs = false;
vector<PseudoJet> fjInputs;

//

for(int i=0;i<npart;i++)
{

    getline(file,line);

    stringstream s(line);

    Particle p;

    int mother1;
    int mother2;
    int color1;
    int color2;

    double life;
    double spin;


    s >> p.id
      >> p.status
      >> mother1
      >> mother2
      >> color1
      >> color2
      >> p.px
      >> p.py
      >> p.pz
      >> p.E
      >> life
      >> spin;



    // Higgs
   if(abs(p.id)==25)
{

higgs = PseudoJet(
    p.px,
    p.py,
    p.pz,
    p.E
);

foundHiggs = true;


    cout<<"HIGGS FOUND : "
        <<"E="<<p.E
        <<" px="<<p.px
        <<" py="<<p.py
        <<" pz="<<p.pz
        <<endl;


    continue;
}



    // final state particles for jets
    
if(p.status==1)
{

    
G = gRandom->Gaus(0,Rj);


double smeared_E =
    p.E*(1.0 + G);

    double scale =
        smeared_E/p.E;


    fjInputs.push_back(
        PseudoJet(
            p.px*scale,
            p.py*scale,
            p.pz*scale,
            smeared_E
        )
    );

}

} 

//

           if(fjInputs.size()<2)
    continue;

if(isSignal && !foundHiggs)
{
    cout<<"No Higgs in event "<<event<<endl;
    continue;
}
	if(isSignal && !foundHiggs)
{
    cout<<"No Higgs in event "<<event<<endl;
    continue;
}


            //=========================
            // FastJet
            //=========================


            JetDefinition jet_def(
                ee_kt_algorithm
            );



            ClusterSequence cs(
    fjInputs,
    jet_def
);






            vector<PseudoJet> jets =
            sorted_by_E(
            cs.inclusive_jets()
            );

		cout << "Event " << event
     << "  fjInputs = " << fjInputs.size()
     << "  jets = " << jets.size()
     << endl;


PseudoJet dijet;

if (jets.size() >= 2)
{
    dijet = jets[0] + jets[1];
}
else if (jets.size() == 1)
{
    dijet = jets[0];
}
else
{
    continue;
}
            // recoil mass for signal

   
//=========================
// Jet energy resolution smearing
//=========================

if (isSignal)
{
    mass = higgs.m();

    m_rec = recoilMass(
        higgs.E(),
        higgs.px(),
        higgs.py(),
        higgs.pz()
    );

    cos_theta = getCosTheta(
        higgs.px(),
        higgs.py(),
        higgs.pz()
    );
}
else
{
    mass = dijet.m();

    m_rec = recoilMass(
        dijet.E(),
        dijet.px(),
        dijet.py(),
        dijet.pz()
    );

    cos_theta = getCosTheta(
        dijet.px(),
        dijet.py(),
        dijet.pz()
    );
}

//

sum_E = 0.0;
sum_PT = 0.0;

for (const auto &j : jets)
{
    sum_E += j.E();
    sum_PT += j.pt();
}

cout<<"FILL TREE : mass="
    <<mass
    <<" mrec="
    <<m_rec
    <<endl;

  jet_E = jets[0].E();

 //========================
// Detector smearing
//========================

double sigmaMass = 0.03;   // 3%

double Gmass = rng->Gaus(0.0, sigmaMass);

smeared_mass = mass * (1.0 + Gmass);

smeared_jet_E = jet_E * (1.0 + G);



tree->Fill();

        } // close if(line=="<event>")

    } // close while(getline(file,line))

tree->Write();

out->Close();


cout<<"Created "
    <<rootfile
    <<endl;


} // close convert()


//======================================
// Main
//======================================

int main(int argc,char **argv)
{


    if(argc!=4)
    {

        cout
        <<"Usage:"<<endl
        <<"./convert_root input.lhe output.root TreeName"
        <<endl;


        return 1;

    }



    convert(argv[1],
            argv[2],
            argv[3]);


    return 0;

}
