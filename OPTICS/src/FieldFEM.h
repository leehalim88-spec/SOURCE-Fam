//---------------------------------------------------------------------------
#ifndef FieldFEMH
#define FieldFEMH

//---------------------------------------------------------------------------
/*
struct MeshLayout
{
    int    pot_output, symmetry, n_section;
    int    i1, j1, i2, j2;
    int    *ja, *ia, *iele, *ielea;

    string title, type[51], inc, data_line[251];
    int    section, data_line_count;
    int    n_pl, n_coil, n_el, n_diel, n_pot;
//    int    *ln_start, *ln_end;

    double *za, *epmu, *cj;

    double pot_ini[21], pot_fin[21], pot_step[21];
};

struct NodeData
{
    double z, r, pot, d;
    int    dz, dr;
};

struct LensDeflElement
{
    int    ja, jb, ia, ib;
    double par;
    double *vol;

    int    nt;
    double theta, turns, dr;
    double theta1[5], theta2[5], vdef[5];
    string type;
};

struct FEMCoefficients
{
  double p0, p1, p2, p3, p4;
};

struct FGCoefficients
{
  double *fa, *fb, *ga, *gb;
};

struct FourierCoefficients
{
  double *am;
};

struct ICDCoefficients
{
  double d0, d1, d2, d3, d4;
};

struct AxialFieldFunction
{
    double *fn;
};


extern MeshLayout           mesh;
extern NodeData*            node;
extern LensDeflElement*     lens_pl;
extern LensDeflElement*     lens_coil;
extern LensDeflElement*     lens_el;
extern LensDeflElement*     lens_diel;
extern LensDeflElement*     defl_coil;
extern LensDeflElement*     defl_fe;
extern LensDeflElement*     defl_el;
extern AxialFieldFunction*  AF;

extern FILE*                af_file;
extern FILE*                pot_file;
extern FILE*                cct_file;
*/

void Find_FEM_Mesh_Type(int n_rline);
void Set_FEM_Mesh();
void Get_Mesh_Ref_Lines(int ln1, int *n_zline, int *n_rline, string *line_jz, string *line_iz);
void Set_Mesh_Line_Ref(int n_zline, int n_rline, string line_jz, string line_iz);
void Read_Node_Coordinates(int ln1, int n_zline, int n_rline, double coor[]);
void Set_Fine_Node_Coordinates(double coor[], int n_zline, int n_rline, string zr);
void Read_Componenet_Data();
void Set_Number_of_Potentials();

void Compute_Lens_Electrode_Field();
void Mark_Components_Mesh_Elements(int n_com, LensDeflElement comp[]);
void Set_Components_Constants(int n_com, LensDeflElement comp[], double cc[]);
void Read_Boundary_Potentials();
void Set_Length_Along_Boundary(double s1[], double z1[], double r1[], int ip);
void Read_vl_vo_vr(int *ln1, int ln2, int i1, double z1[], string ID);
void Set_Axial_Coordinates_On_Axis();
void Compute_Potentials ();
void Compute_Unit_Potentials(int ne, FEMCoefficients coef[], ICDCoefficients icd[],
     double c[], double sol[]);
void Reset_Coefficients_P_and_C(int nf, int ne, FEMCoefficients coef[], double c[]);
void Compute_ICD_Coefficients(int i2, int is, FEMCoefficients coef[], ICDCoefficients icd[]);
void Solve_FEM_Equations_by_ICCG(int i2, int is, FEMCoefficients coef[], ICDCoefficients icd[],
     double c[], double sol[], int ne);
void Multiply_FE_Matrix_by_a_Vector(int i2, int is, FEMCoefficients coef[], double y[], double s[]);
void Solve_FEM_Equations(int i2, int is, ICDCoefficients icd[], double p[], double v[]);
void Get_Axial_Potentials(int m);
void Write_Out_Axial_Field_Function(AxialFieldFunction AF[]);
void Compute_Elens_Overall_Axial_Potential(int EleNum, double vele[]);
void Write_Out_Potentials_at_Mesh_Nodes(int n, int mh);

void Compute_Lens_Polepiece_Field();
void Compute_Lens_Circuit_Field();
void Compute_Vector_Potentials();
void Compute_Axial_Flux_Density();
void Get_Axial_Flux_Density();
void Get_Derivatives(double x[], double y[], double y1[], int n);
void Compute_Cubic_Spline_Coefficients
    (double x[], double y[], double b[], int n, double a[] , double d[]);
void Convert_Vector_Potentials_to_Fluxes();

void Compute_Saturation_Lens_Field();
void Read_BH_curves_data();
void Compute_Saturation_Vector_Potentials();
void Set_s1_and_s2(int nmag, double bb, double* s1, double* s2);
void Calculate_Max_Absolute_Residual(double c[], int is, double* cmax);
void Write_Out_Flux_Densities_in_Circuits();

void Compute_Mag_Defl_Field();
void Compute_Mag_Defl_Potentials();
void Set_Mag_Fourier_Coefficients(FourierCoefficients FC[]);
void Set_Coefficients_gfm(int n, int m1, double gfm[], FourierCoefficients FC[]);
void Get_Axial_Defl_Field_Functions(int m1, int mh);

void Compute_Ele_Defl_Field();
void Compute_Ele_Defl_Potentials();
void Set_Ele_Fourier_Coefficients(FourierCoefficients FC[]);
double integrate_function(double x1, double x2, double v1, double v2, int mh);

void Initialize_FieldCOM_Memory();
void Free_FieldCOM_Memory();

void Initialize_Mesh_Memory();
void Free_Mesh_Memory();



//  overloaded functions

//  ***** for lens scalar potential computation
void Generate_Coefficients_P(int nf, FEMCoefficients coef[]);
void Set_Coefficients_F(double f[], int i, int j);
void Set_Right_Hand_Side_C(int is, int m, double c[]);
void Get_Potential_V_From_sol(int m, double sol[]);

//  ***** for lens vector potential computation
void Generate_Coefficients_P(int i3, int is, FGCoefficients FG, FEMCoefficients coef[], double c[]);
void Set_Coefficients_F(double f[], double g[], int j);
void Get_Potential_V_From_sol(int i3, int is, double sol[]);

//  ***** for saturated lens vector potential computation
void Generate_Coefficients_P(int i3, double fa[], FEMCoefficients coef[]);
void Set_Coefficients_F(double f[], double g[]);
void Set_Right_Hand_Side_C(int i3, double ga[], double c[]);
void Get_Potential_V_From_sol(double eps, double sol[], int i3, int is, int* itest);

// ***** for Mag. deflection potential computation
void Generate_Coefficients_P
     (int i3, int nf, int n, int mh, double gfm[], FGCoefficients FG,
      FEMCoefficients coef[], double c[]);
void Set_Coefficients_F(double fa[], double ga[], double gfm[], int j, int nc, int mh);

// ***** for Ele. deflection potential computation
void Generate_Coefficients_P
     (int mh, int nf, FGCoefficients FG, FourierCoefficients FC[],
      FEMCoefficients coef[], double c[]);
void Set_Coefficients_F(int j, int mh, double fa[]);

//---------------------------------------------------------------------------
#endif
