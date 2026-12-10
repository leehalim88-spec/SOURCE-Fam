//---------------------------------------------------------------------------
#ifndef potCOMH
#define potCOMH

#include "AberGRA.h"

extern double min_pot, max_pot;

void    Read_Potential_At_Mesh_Nodes(double vp[], int H13, int nk);
void    Compute_Elens_Potential(int EleNum, double vele[]);
void    Compute_Mlens_Potential();
void    Compute_Def_Potential(int DefNum, int H13);
void    Find_Min_and_Max_Pot();

void    Set_EP_Plot_Box(TImage* Image1, PlotBox box[], int FS);
void    Set_EP_Graph(int width, int height);
void    Plot_Component_Graph(TCanvas *pCanvas, int bound, int FS);
void    Set_EP_Lines_Parameters(int *num_lines);
void    Plot_EquiPotential_lines
        (TCanvas *pCanvas, int num_lines, int width, int height, int FS);
void    Plot_Each_EP_Line(TCanvas *pCanvas, int width, int height, int n, int FS);
//---------------------------------------------------------------------------
#endif
