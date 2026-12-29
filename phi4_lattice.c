// Scalar phi^4 theory in 1D Euclidean space using Metropolis algorithm
#include <TCanvas.h>
#include <TGraph.h>
#include <TRandom3.h>
#include <TMath.h>
#include <iostream>
#include <vector>

const int N = 100;           // number of lattice sites
const int Nsteps = 100000;   // MCMC steps
const double m2 = -4.0;      // mass term (negative for spontaneous symmetry breaking)
const double lambda = 1.0;   // coupling constant
const double delta = 0.5;    // proposal width
const int thermalize = 1000; // thermalization steps

TRandom3 rng(42);

// Action: local change in phi^4 theory
double dS(const std::vector<double> &phi, int i, double phi_new)
{
    double phi_old = phi[i];
    int ip1 = (i + 1) % N;
    int im1 = (i - 1 + N) % N;

    // Old and new action contributions at site i
    double oldS = 0.5 * (phi[ip1] - phi_old) * (phi[ip1] - phi_old) + 0.5 * (phi_old - phi[im1]) * (phi_old - phi[im1]) + 0.5 * m2 * phi_old * phi_old + 0.25 * lambda * TMath::Power(phi_old, 4);

    double newS = 0.5 * (phi[ip1] - phi_new) * (phi[ip1] - phi_new) + 0.5 * (phi_new - phi[im1]) * (phi_new - phi[im1]) + 0.5 * m2 * phi_new * phi_new + 0.25 * lambda * TMath::Power(phi_new, 4);

    return newS - oldS;
}

void phi4_lattice()
{
    std::vector<double> phi(N, 0.0);     // initialize all phi values to 0
    std::vector<double> phi_avg(N, 0.0); // running average
    double sum2 = 0;                     // sum of phi^2 over sites and steps
    long accepted = 0;

    // MCMC loop
    for (int step = 0; step < Nsteps; ++step)
    {
        for (int i = 0; i < N; ++i)
        {
            double proposal = phi[i] + rng.Uniform(-delta, delta);
            double dS_val = dS(phi, i, proposal);

            if (dS_val < 0 || rng.Rndm() < TMath::Exp(-dS_val))
            {
                phi[i] = proposal; // accept
                ++accepted;
            }
        }

        // Accumulate averages after thermalization
        if (step >= thermalize)
        {
            for (int i = 0; i < N; ++i)
            {
                phi_avg[i] += phi[i];
                sum2 += phi[i] * phi[i];
            }
        }
    }

    // Normalize averages
    int nAverage = Nsteps - thermalize;
    for (int i = 0; i < N; ++i)
        phi_avg[i] /= nAverage;

    std::cout << "acceptance: " << double(accepted) / N / Nsteps << std::endl;
    std::cout << "<phi^2>:    " << sum2 / N / nAverage << std::endl;

    // Plot the field average over the lattice
    TCanvas *c = new TCanvas("c", "phi4", 800, 600);
    TGraph *g = new TGraph(N);
    for (int i = 0; i < N; ++i)
        g->SetPoint(i, i, phi_avg[i]);

    g->SetTitle("Average field;lattice site;#LT#phi#GT");
    g->SetLineColor(kRed + 1);
    g->SetLineWidth(2);
    g->Draw("AL");
    c->SaveAs("phi_average.png");
}