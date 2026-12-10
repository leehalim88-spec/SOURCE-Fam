//----------------------------------------------------------------------------
#ifndef AberCOMH
#define AberCOMH
//----------------------------------------------------------------------------
struct AberFlags
{
    int     in[6][6][6], i4[6][6][6];
    double  adm1, ade1, afm1, afe1, ahm1, ahe1,
            adm2, ade2, afm2, afe2, ahm2, ahe2,
            adm3, ade3, afm3, afe3, ahm3, ahe3,
            adm4, ade4, afm4, afe4, ahm4, ahe4,
            adm5, ade5, afm5, afe5, ahm5, ahe5;
};

struct OneDArray
{
        int    ntype;
        double zc, rs, sf;
        String status[4];
};

struct AutofocusVariables
{
        int    n_par, n_vpar;
        int    *status, *link[51];
        double *wg, *eps, *par, *vpar, *ratio;
        String *vname;
};


//---------------------------------------------------------------------------
void    Compute_Focusing_Fields_and_Rays();
void    Divide_Column_Into_Field_Regions ();
void    Calculate_Z_Range_Of_Each_Element
        (int nz, double z0[], double zl, double scale,
        int *element_counter, double za[], double zb[]);
void    Check_If_Lens_Fields_Outsiade_Zoi
        (int element_counter, double za[], double zb[]);
void    Set_Field_Regions(int element_counter, double za[], double zb[]);
double  Za_or_Zb_Max (double za[], int istart, int iend);
void    Reset_Number_Of_Intervals ();
void    Set_Initial_NJ_For_Field_Regions ();
void    Check_If_Zap_In_Drift_Region (int *ap_drift);
void    Check_If_Zcr_In_Rrift_Region (int *zc_drift);
void    Set_Z_For_Drift_Regions ();
void    Set_Z_For_Field_Regions ();
void    Adjust_Integration_Intervals(int *flag_adj);
void    Check_Field_For_Each_Element(int lens_type, double f[], int *violation);

void    Find_Image_Planes();
void    Find_Z_Positions_Of_Ray_Ra_Crossing_Axis ();
double  Set_Z_Where_Ra_Equal_To_Zero (int j, double ra[]);
void    Locate_A_Possible_Real_Image_Plane
        (int *image_not_found, double zb_ini, int kd);
void    Locate_Intermediate_And_Final_Image_Planes
        (int *image_not_found, double zb_ini, int kd);
void    Display_Positions_Of_Inter_Images();
void    Finalise_Chosen_Image_Plane ();

void    Set_Mag_and_Elec_Lens_Fields ();
void    Set_Mag_Lens_Field ();
void    Set_Ele_Lens_Field ();
void    Get_Ref_Number_Of_Field_Range
        (double zs, double ze, int* j1, int* j2);
void    Quintic_Interpolate
        (double x[], double y[], int n, double xi[],
        double yi[], double yi1[], double yi2[], double yi3[],
        double yi4[], int nia, int nib, int flag);
void    New_Spline_Fit
        (double x[], double y[], int n, double y2[], double y4[]);

void    Apply_Electrode_Potential_Constraints (int j_va);
void    Set_RK_Interval_Length ();
void    Compute_Rays_Ra_and_Rb ();
void    Compute_Lens_Paraxial_Rays (double r[], double r1[]);
void    Compute_Focusing_Functions (double ff[], double ffm[]);
void    Compute_Mid_Values (double b[], double bm[]);
void    Convert_Reduced_Rays_To_Real_Rays
        (double ra[], double ra1[], double rb[], double rb1[]);
void    Compute_Rai_Ra1i_and_Rbi ();
double  Set_Ray_Values_At_A_Given_Plane (double zp, double r[]);
void    Compute_M_and_Theta ();
void    Integrate_A_Function(double x[], double f[], int n, double g[]);
void    Compute_Complex_Rays_Wa_and_Wb ();

void    Do_Autofocus_Cycles();
void    Copy_Focusing_Variables_Into_Temp_Data(OneDArray data[]);
void    Auto_Focus (OneDArray data[], int *pfocused);
void    Set_Master_Array_For_Autofocus(OneDArray data[]);
void    Set_Adjustable_Array_For_Autofocus ();
void    Ray_Solution (int nerr, int nvar, double avar[], int *pfocused);
void    Set_Focus_Merit_Function(int nerr, double *mf, double ra_zcr[]);
void    Calculate_Ra_Derivatives_To_Variable
        (int nerr, int nvar, double avar[], double ra0_zcr[], double ra_der[]);
void    Set_Damping_Factor
        (double *damp, double damp1, double *damp2, int numd);
void    Calculate_Focus_Matrix
        (int nerr, int nvar, double ra0_zcr[], double ar[], double ad[], double ra_der[]);
void    Set_Focus_Matrix
        (int nvar, double ar[], double ad[], double ad0[], double damp);
void    Solve_Refine_Matrix_Equation (double p[], double q[], int l1);
int     Check_If_Specified_Focus();
int     Find_If_This_Section_Is_Over_Focused(int n);
void    Reset_Strengths_Of_Lenses(int n, double afactor);
void    Reset_Variable_Focusing_Parameters(double avar[]);

void    Restore_Master_Array (double avar[]);
void    Restore_Focus_Variables_From_Master_Array ();
void    Reset_Electrode_Potentials ();
void    Write_Out_Non_Focus_Message
        (int kf, int k_log, double ra[], double ra1[], double rai[]);

void    Compute_Deflection_Rays ();
void    Set_Deflection_Fields
        (String ID, String def_type, int ndef, Deflector mstdef[]);
void    Compute_Rays_wm_ws_and_wt
        (Complex wd[], Complex wd1[], String def_type);
void    Integrate_a_Complex_Function
        (double x[], Complex w[], int n, Complex wi[]);
void    Modify_Paraxial_Rays_for_Aperture_Case(Complex wr[]);
Complex Set_Ray_Values_at_a_Given_Plane(double zp, Complex wr[]);
void    Modify_Rb_Ray_for_Aperture_Case();
double  Set_Ra_Rb_Values_at_a_Given_Plane(double zp, double wr[]);
void    Compute_Deflection_Properties();

void    Compute_2nd_Derivatives_of_Rays();
void    Reset_Deflection_Functions();
void    Normalize_Paraxial_Rays();
void    Compute_3rd_Order_Geo_AB_Coefs();
void    Set_Ray_Present (int asy);
void    Set_Flags_in_and_i4 (int flg[][6][6], int n, int asy);
void    Sort_Dummy_Arguments(int i, int j, int k, int l, int m,
        int index[], int istart, int iend);
int     Max_Dummy(int a[], int istart, int iend);
void    Store_Paraxial_Rays(int asy);
void    Initialize_AB_Coeffs();
void    Compute_Normal_3rd_Order_Geo_AB_Coefs();
Complex Normal_3rd_Order_Geo_AB_Coefs(int k1, int k2, int k3);
void    Set_Deflection_Flags (int k1, int k2, int k3, int k4, int k5);
void    Compute_Fourfold_3rd_Order_Geo_AB_Coefs();
Complex Fourfold_3rd_Order_Geo_AB_Coefs(int k1, int k2, int k3);
void    Compute_1st_Order_Chro_AB_Coefs();
Complex First_Order_Chro_AB_Coefs(int k1, int asy);

void    Compute_Primary_AB_At_Corner_Of_Image_Plane ();
void    Set_Parameters_At_Corner ();
void    Set_Ordinary_3rd_Order_Geo_AB_At_Corner ();
void    Set_1st_Order_Chro_AB_At_Corner ();
void    Set_Fourfold_3rd_Order_Geo_AB_At_Corner ();
void    Set_Overall_Primary_AB ();
double  abs2 (Complex a, Complex b);
double  abs3 (Complex a, Complex b, Complex c);
double  sumsq (double a[], int i, int j);
//---------------------------------------------------------------------------
#endif


