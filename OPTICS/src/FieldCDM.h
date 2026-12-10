//---------------------------------------------------------------------------
#ifndef FieldCDMH
#define FieldCDMH
//---------------------------------------------------------------------------
struct SubElectrode
{
    double zrt[7], v, sigma;
};

struct GeoParameters
{
  double z0, z1, z2, r0, r1, r2, th0, dth, rp, thp, al, cosa, sina;
  double c1, c2, d1, d2, e1, e2, fp;
}
;

struct Computingparameters
{
  double c1, c3, al5, x1, x2, y1, y2, cos1, sin1, cos2, sin2, cos3, sin3,
         cos4, sin4, cos20, sin20;
}
;

void Compute_Electrode_Defl_Field();
void Read_DeflElectrode_data(int *num_ele);
void Set_SubElectrodes(int num_ele, int *num_subele);
void Set_Coefficient_P_of_Matrix_Equation(int num_subele);

void Set_Coefficient_P_of_Matrix_Equation(int num_subele, double p[]);
double Compute_P_For_Four_Quadrants(double zp);
double Compute_Potential_From_One_Subelectrode(double th, double zp);
double Simpson_Integration(double func(double x), double x1, double x2);
double function1(double x);
double function2(double x);


void Solve_Full_Matrix_Equation(double p[], double v[], int lm);
void Compute_Capacitance(int num_subele, double *capp);
void Compute_Axial_Ele_Def_Fields(int num_subele);
void Set_Axial_Ele_Def_Field_Functions(double zp, int i);

//---------------------------------------------------------------------------
#endif
