//---------------------------------------------------------------------------
#ifndef PlotIcsH
#define PlotIcsH
//---------------------------------------------------------------------------
#include <Classes.hpp>
#include <Controls.hpp>
#include <StdCtrls.hpp>
#include <Forms.hpp>
#include <ComCtrls.hpp>
#include <ExtCtrls.hpp>
//---------------------------------------------------------------------------

//struct PlotConditionData
//{
//    double alpha, xb, yb, xm, ym, xs, ys, xt, yt, dfd,
//           dvv0, dvv, vi, dvv_step, scale;
//    int    nsb, ngrid, nring, ndot, nchro, nseed, kray, kbin, kbinm;
//    String PlotType, PlotEffect, BeamShape, AutoScale;
//};

struct AberrationPolynomial
{
    Complex  wsp;
    Complex *wdi, *was, *wfc, *wco1, *wco2, *wco3, *spot_centre;
    Complex wch1, *wch2;
};

struct ShapedBeamPolynomial
{
    Complex wdi, was, wfc, wco1, wco2, wco3, wch2;
};

struct SpotSize
{
    double *dx, *dy;
};

struct SpotGrid
{
    int    ng, nb;
    double *xg, *yg, *xb, *yb;
};

struct ContourData
{
    double xc, yc, scale, ds;
    double *x, *y;
};

struct HistogramParameters
{
  double *cont, *xcont, *ycont, *xcoor, *ycoor;
  double *dcont, *dz, *dr;
  double cmax;
}
;

struct RandomNumberGenerator
{
  double x[98][7];
  long   i1[7], i2[7], i3[7];
}
;

//---------------------------------------------------------------------------
class TIcsForm : public TForm
{
__published:	// IDE-managed Components
        TPanel *Panel1;
        TLabel *Label1;
        TLabel *Label2;
        TLabel *Label4;
        TLabel *Label3;
        TLabel *Label5;
        TLabel *Label6;
        TLabel *Label7;
        TLabel *Label8;
        TLabel *Label9;
        TLabel *Label10;
        TLabel *Label11;
        TLabel *Label12;
        TLabel *Label13;
        TLabel *Label14;
        TLabel *Label15;
        TLabel *Label16;
        TLabel *Label17;
        TLabel *Label19;
        TLabel *Label20;
        TLabel *Label21;
        TComboBox *ComboBox1;
        TComboBox *ComboBox2;
        TComboBox *ComboBox3;
        TEdit *Edit1;
        TEdit *Edit7;
        TEdit *Edit6;
        TEdit *Edit9;
        TEdit *Edit8;
        TEdit *Edit2;
        TEdit *Edit3;
        TButton *Button1;
        TEdit *Edit10;
        TEdit *Edit11;
        TEdit *Edit12;
        TCheckBox *CheckBox1;
        TEdit *Edit13;
        TUpDown *UpDown1;
        TUpDown *UpDown2;
        TUpDown *UpDown3;
        TEdit *Edit14;
        TEdit *Edit4;
        TEdit *Edit5;
        TLabel *Label22;
        TLabel *Label23;
        TEdit *Edit15;
        TEdit *Edit16;
        TLabel *Label24;
        TEdit *Edit17;
        TLabel *Label26;
        TButton *CloseButton;
        void __fastcall ComboBox3Click(TObject *Sender);
        void __fastcall CheckBox1Click(TObject *Sender);
        void __fastcall Button1Click(TObject *Sender);
        void __fastcall ComboBox1Click(TObject *Sender);
        void __fastcall ComboBox2Click(TObject *Sender);
        void __fastcall FormActivate(TObject *Sender);
        void __fastcall Edit1KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall Edit2KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall Edit3KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall Edit4KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall Edit5KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall Edit6KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall Edit7KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall Edit8KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall Edit9KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall Edit13KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall Edit14KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall Edit15KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall Edit16KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall Edit17KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall CloseButtonClick(TObject *Sender);
private:	// User declarations
        struct PlotConditionData
        {
                double alpha, xb, yb, xm, ym, xs, ys, xt, yt, dfd,
                       dvv0, dvv, vi, dvv_step, scale;
                int    nsb, ngrid, nring, ndot, nchro, nseed, kray, kbin, kbinm;
                String PlotType, PlotEffect, BeamShape, AutoScale;
        };

    PlotConditionData       IcsData;
    AberrationPolynomial    *ap;
    SpotSize                *ssize;
    SpotGrid                sgrid;
    ShapedBeamPolynomial    sbap;

    ContourData             contour;
    HistogramParameters     hist;
    RandomNumberGenerator   random;

    int                     main_field, sub_field, tert_field, shaped_beam;
    int                     num_sb, num_spot, num_dot;
    double                  grid_length, grid_scale, ab_scale, scale_length;
    double                  *xdef, *ydef;
    Complex                 *si, *wbi, *spot;
    Complex                 wabn[6][6][6], wab4[6][6][6], wabc[6];

    int active_count;
    void __fastcall Resize_ComboBox(TComboBox* ComboBox);
    void __fastcall Resize_UpDown(TUpDown* UpDown);
    void __fastcall Resize_Edit(TEdit* Edit);
    void __fastcall Resize_Label(TLabel* Label);

public:		// User declarations
        __fastcall TIcsForm(TComponent* Owner);

        void __fastcall Initialize_IcsData();
        void __fastcall Set_PlotIcs_Table();
        void __fastcall Get_IcsData();
        void __fastcall Store_IcsData();
        void __fastcall Plot_Aberration_Effect(TImage* Image1, int kc, int FS);
        void __fastcall Get_Aberration_Coefficients();
        void __fastcall Plot_Spot_Diagram(TImage* Image1, int kc, int FS);

        void __fastcall Set_Ray_Positions();
        void __fastcall Set_Ray_Slopes();
        void __fastcall Compute_3rd_Order_AP();
        void __fastcall Set_Normal_AP (Complex wm, Complex ws, Complex wt, int nc, int ksb);

        void __fastcall Plot_Spots(TImage* Image1, int kc, int FS);
        void __fastcall Set_Spot_Grid (int width, int height);
        void __fastcall Draw_Spot_Grid (TCanvas *pCanvas, int FS);

        void __fastcall Plot_Spot_Shape(TCanvas *pCanvas, int FS);
        void __fastcall Compute_Spot_Shape(double xspot[], double yspot[], double dvv, int nc, int ksb);
        void __fastcall Plot_Each_Spot(TCanvas *pCanvas, double xspot[], double yspot[], int nc, int ksb, int FS);
        void __fastcall Plot_Distorted_Grid(TCanvas *pCanvas, double xsb[], double ysb[], int ngb, int FS);
        void __fastcall Draw_Scale_Bar(TCanvas *pCanvas, int width, int height, int FS);

        void __fastcall Set_Required_Spot_Scale();
        void __fastcall Compute_Spot_Size(double xspot[], double yspot[], int nc, int kch, int ksb);
        void __fastcall Compute_Scale(int nx, int ny);
        void __fastcall Round_Scale(double *scale);
        void __fastcall Write_Parameter_Table(TCanvas *pCanvas, int width, int height, int FS);
        void __fastcall Write_Spot_Parameters();


        void __fastcall Plot_Current_Density_Contour(TImage* Image1, int kc, int FS);
        void __fastcall Plot_Current_Density_Contour();
        void __fastcall Set_Required_Contour_Scale();
        void __fastcall Compute_AB_Vector(double *xspot, double *yspot, Complex si, double dvv, int ksb);

        double __fastcall Normalise_Value(double x);
        void __fastcall Plot_Contour_and_Histogram(TImage* Image1, int kc, int FS);
        void __fastcall Set_Histogram_Boxes();
        void __fastcall Set_Random_Number_Generators();
        void __fastcall Compute_and_Store_Current_Density();
        double __fastcall Random_Number(int l);
        void __fastcall Gauss_Radius(double *xg, double *yg);
        double __fastcall Get_Gauss(double u);
        void __fastcall Add_Shaped_Beam_AP(Complex wm, Complex ws, Complex wt, Complex wb);
        void __fastcall Reset_Constant_AP();
        void __fastcall Store_Spot(double xspot, double yspot);
        void __fastcall Plot_Contour(TCanvas *pCanvas, const PlotBox& box, int FS);
        void __fastcall Plot_Histogram(TCanvas *pCanvas, const PlotBox box[], int FS);
};
//---------------------------------------------------------------------------
extern PACKAGE TIcsForm *IcsForm;
//---------------------------------------------------------------------------
#endif
