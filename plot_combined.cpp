#include <TCanvas.h>
#include <TFile.h>
#include <TTree.h>
#include <TH1F.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TPad.h>

using namespace std;


void normalize(TH1F *h)
{
    if(h->Integral()>0)
        h->Scale(1.0/h->Integral());
}


void drawPlot(
TTree *TreeS,
TTree *TreeB,
string var,
string title,
int bins,
double xmin,
double xmax
)
{

    TH1F *hs =
    new TH1F(
        ("hs_"+var).c_str(),
        title.c_str(),
        bins,
        xmin,
        xmax
    );


    TH1F *hb =
    new TH1F(
        ("hb_"+var).c_str(),
        title.c_str(),
        bins,
        xmin,
        xmax
    );


    TreeS->Draw(
        (var+">>"+hs->GetName()).c_str()
    );


    TreeB->Draw(
        (var+">>"+hb->GetName()).c_str()
    );


    normalize(hs);
    normalize(hb);


    hs->SetLineColor(kRed);
    hb->SetLineColor(kBlue);


    hs->SetLineWidth(3);
    hb->SetLineWidth(3);



    double ymax =
    max(
        hs->GetMaximum(),
        hb->GetMaximum()
    );


    hs->SetMaximum(1.3*ymax);



    hs->Draw("HIST");
    hb->Draw("HIST SAME");



    TLegend *leg =
    new TLegend(
        0.60,
        0.70,
        0.88,
        0.88
    );


    leg->AddEntry(
        hs,
        "Signal",
        "l"
    );


    leg->AddEntry(
        hb,
        "Background",
        "l"
    );


    leg->Draw();

}



int main()
{

gStyle->SetOptStat(0);


TFile *fs =
TFile::Open("signal.root");


TFile *fb =
TFile::Open("background.root");


TTree *TreeS =
(TTree*)fs->Get("TreeS");


TTree *TreeB =
(TTree*)fb->Get("TreeB");



TCanvas *c =
new TCanvas(
"c",
"Signal vs Background",
1200,
900
);



c->Divide(2,2);



c->cd(1);

drawPlot(
TreeS,
TreeB,
"m_rec",
"Recoil mass [GeV]",
60,
0,
200
);



c->cd(2);

drawPlot(
TreeS,
TreeB,
"sum_E",
"Total Energy [GeV]",
60,
0,
450
);



c->cd(3);

drawPlot(
TreeS,
TreeB,
"sum_PT",
"Total pT [GeV]",
60,
0,
250
);



c->cd(4);

drawPlot(
TreeS,
TreeB,
"cos_theta",
"cos(theta)",
60,
-1,
1
);



c->SaveAs(
"plots_SB/all_variables.png"
);


c->SaveAs(
"plots_SB/all_variables.pdf"
);



return 0;

}
