//----------------------------------------------------------------------------
#ifndef AberGRAH
#define AberGRAH

//----------------------------------------------------------------------------
struct PlotBox
{
    double xl, yt, xr, yb;
};

struct MeshGraph
{
    double length, length_y, z_max, r_max, zr_max;
    double *z, *r;
    double aspect_ratio, aspect_ratio_FS;
};

extern struct PlotBox       box[6];
extern struct MeshGraph     mesh_gra;


void    Set_Plot_Box(TImage* Image1, PlotBox box[], int ID, int FS);
void    Draw_Plot_Box (TCanvas *pCanvas, const PlotBox& box, int ID, int FS);
void    Plot_Field_Function
        (TCanvas *pCanvas, const PlotBox& box, double f[], int nf, int ID);
void    Write_Field_Text
        (TCanvas *pCanvas, const PlotBox &box, double r_min, double r_max,
        int nf, int ID, int FS);
void    Set_Same_Scale_For_Ray_Pencils(double xa[], double xb[], int n, double *p_max);
void    Plot_Pencil_Rays
        (TCanvas *pCanvas, const PlotBox& box, double z[], double* r[10], double p_max, int FD, int ID, int FS);
void    Plot_Rays
        (TCanvas *pCanvas, const PlotBox& box, double r[], int FD, int ID, int FS);
void    Draw_Inter_Image_And_Aperture_Plane
        (TCanvas *pCanvas, const PlotBox& box, double r_range,
         double xscale, double yscale, String ID, int FS);
void    Write_Box_Title (TCanvas *pCanvas, int width, int yp, String title, int FS);
void    Write_Ray_Text
        (TCanvas *pCanvas, const PlotBox &box, double r_min, double r_max,
         int FD, int ID, int FS);
void    Plot_Field_and_Rays(TImage* IMage1, String caption, int ID, int kc, int FS);
void    Plot_Chosen_Field_or_Ray
        (TCanvas *pCanvas, int ID, int i_num, double f_plot[], int FS);

void    Plot_Original_Fields(TImage* Image1, TRichEdit* RichEdit1, String fname,
                             String caption, int ID, int kc, int FS);
void    Set_Original_Field_Plot_Box(PlotBox box[], int Width, int Height);
void    Plot_Chosen_Original_Field
        (TCanvas *pCanvas, String fname, int ID, int i_num, int FS);
void    Plot_Original_Field_Function(TCanvas *pCanvas, const PlotBox& box,
        double z[], double f[], int nf, int i, int ID, int FS);
void    Write_Original_Field_Text
        (TCanvas *pCanvas, const PlotBox &box,
        double z_min, double z_max, double r_min, double r_max,
        int i, int ID, int FS);

void    Plot_FEM_Mesh(TImage* Image1, int kc, int FS);
void    Plot_FEM_Mesh(TImage* Image1, int kc);
void    Plot_FEM_Mesh(TForm*  Image1);
void    Set_Mesh_Plot_Box(TImage* Image1, PlotBox box[], int FS);
void    Set_Mesh_Graph(int width, int height);
void    Plot_Mesh_Graph(TCanvas *pCanvas, int FS);
void    Plot_Component
        (TCanvas *pCanvas, int ia, int ib, int ja, int jb, TColor cl, int FS);
void    Plot_Grid_Line(TCanvas *pCanvas, double x[], double y[],
        int n1, int n2, int nstep, int FS);
void Draw_Mesh_Scale_Bar(TCanvas *pCanvas, int width, int height,
                         double Zoom1_H, double Zoom1_V, int FS);
void    Plot_EquiPot_Lines(TImage* Image1, int kc, int FS);

void Plot_Column_Configuration(TImage* Image1, String caption,
                               int ID, int kc, int FS);
double  Set_Max_Column_Radius();
void    Plot_Element_Graph
        (TCanvas *pCanvas, const PlotBox& box, double zc, double z_scale, double r_scale,
         String spec_ID, int i, int FS);
void    Set_Column_Scale
        (const PlotBox& box, double column_rmax, double *z_scale, double *r_scale);
void    Get_Rmax(FILE* msh_file, double scale, double* column_rmax);
void    Plot_Each_Optical_Element
        (TCanvas *pCanvas, const PlotBox& box, String fname,
         double zc, double sf, double z_scale, double r_scale, String spec_ID,
         int i, int FS);
void    Set_Column_Graph
        (double zc, double sf, const PlotBox& box, double z_scale, double r_scale);
void    Plot_Magnetic_Deflector(TCanvas *pCanvas, const PlotBox& box,
        double zc, double sf, double z_scale, double r_scale, int num_coil, int FS);
void    Plot_Deflector_Coil
        (TCanvas* pCanvas, double z_left, double z_right, double r_top, double r_bottom, int FS);

void    Plot_Electrostatic_Deflector(TCanvas *pCanvas, const PlotBox& box,
        double zc, double sf, double z_scale, double r_scale, int num_ele, int FS);
void    Plot_Deflector_Electrode
        (TCanvas* pCanvas, double z_left, double z_right, double r_left, double r_right, int FS);
void    Write_Column_Text
        (TCanvas *pCanvas, const PlotBox &box, double r_min, double r_max, int FS);

void    Initialize_AberGRA_Memory();
void    Free_AberGRA_Memory();
void    Plot_BIO_Deflector(TImage* Image1, int kc, int FS);
void    Set_BIO_Plot_Box(TImage* Image1, PlotBox box[], int num_coil,
                         double* z_range, double* r_range, int FS);
void    Set_Single_BIO_Graph(TCanvas *pCanvas, int width, int height,
                             double z_range, double r_range, int i, int FS);
void    Plot_Circle(TCanvas* pCanvas, double x_centre, double y_centre,
                    double r, int FS);
void    Plot_Saddle_Section(TCanvas* pCanvas, double x_centre, double y_centre,
                            double r2, double phi, int k, int FS);
void    Plot_3D_Toroidal_Section
        (TCanvas* pCanvas, double x_centre, double y_centre, double zl, double zr,
        double r1, double r2, double angle_offset, double phi_1,
        string coil_type, int FS);
void    Plot_3D_Saddle_Section
        (TCanvas* pCanvas, double x_centre, double y_centre, double zp,  double r2,
        double angle_offset, double phi_1, double phi_2, int FS);
void    Set_BIO_Graph(TCanvas *pCanvas, int width, int height,
                      double z_range, double r_range, int i, int FS);

void    Plot_CDM_Deflector(TImage* Image1, int kc, int FS);
void    Set_CDM_Plot_Box(TImage* Image1, PlotBox box[], int num_ele,
                         double* z_range, double* r_range, int FS);
void    Set_CDM_Graph(TCanvas *pCanvas, int width, int height,
                      double z_range, double r_range, int i, int FS);
void    Plot_Electrode_Cross_Section
        (TCanvas* pCanvas, double x_centre, double y_centre, double r1, double r2,
            double theta1, double theta2, int FS);
void    Plot_3D_Electrode
        (TCanvas* pCanvas, double x_centre, double y_centre, double zl, double zr,
        double r1, double r2, double angle_offset,
        double th_1, double th_2, int FS);


//---------------------------------------------------------------------------
#endif

