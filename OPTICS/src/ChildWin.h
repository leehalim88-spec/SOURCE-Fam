//----------------------------------------------------------------------------
#ifndef ChildWinH
#define ChildWinH
//----------------------------------------------------------------------------
#include <Controls.hpp>
#include <Forms.hpp>
#include <Graphics.hpp>
#include <Classes.hpp>
#include <Windows.hpp>
#include <System.hpp>
#include <StdCtrls.hpp>
#include <ComCtrls.hpp>
#include <ExtCtrls.hpp>

#include "EleLens.h"
#include "MagLens.h"
#include "Deflector.h"
#include <Menus.hpp>

#include <complex>
using namespace std;
typedef complex<double> Complex;

//----------------------------------------------------------------------------

//  for AberIO

struct FocusConditionData
{
    String  title;
    int     outray, outfield, outlens, mcr, mcr_ori, mcr_new, mcr_req, mcr_max, mcr_arb, nap;
    double  zoa, zia, source_size, alpha_o, alpha, fb_o, fb,
                 fm, fs, ft, va0, dv, vi, zap, ap_dia, mag, df;
    double bc, rco, slope_br, slope_bc;
    double zmin, zmax;
    double  zcr[21];

};

struct ColumnData
{
    int   nj, nj_ini, nj3, nlev, nleb, ndem, ndes, ndet;
};

struct FocusingAndDeflectionTypeData
{
    String nmain, nsub, ntert;
    int n_clens, nasymp_ob, nasymp_im;
};

struct ElectrodePotential
{
    int    flag, num, start, end;
    double *ratio, *vele;
    String name[51], status[51], link[51];
};
//---------------------------------------------------------------------------

//  for AberCOM

struct FieldRegions
{
    int    num, nj[21], interval[21];
    double za[21], zb[21];
};

struct ImagingRegion
{
    double za, zb;
};

struct LensFields
{
    double *va, *va1, *va2, *va3, *va4, *vm, *vm1;
    double *b, *b1, *b2, *b3, *bm;

};

struct DeflectionFields
{
    int id3, id5;
    Complex *wd1,  *wd3,  *wf1,  *wf3,  *wh1,  *wh3,
            *wd1c, *wd3c, *wf1c, *wf3c, *wh1c, *wh3c;
};

struct ParaxialRays
{
    int    present[6];
    double *z, *zm, *h, *ra, *ra1, *ra_ini, *ra1_ini, *rb, *rb1, *rb_display, *rb1_display;
    double rai[21], ra1i[21], rai_ini[21], rbi[21];
    double h_min;
    Complex *wa,  *wb,  *wm,  *ws,  *wt,
            *wac, *wbc, *wmc, *wsc, *wtc, *wray[6];
};

struct ParaxialProperties
{
    double mag_section[21];
    double *theta;
    double  mag, thi;
    double  dsm, psim, dss, psis, dst, psit;
    double  xb_landi, yb_landi, xm_landi, ym_landi,
            xs_landi, ys_landi, xt_landi, yt_landi;
    Complex wb_slo, wm_slo, ws_slo, wt_slo,
            wb_sli, wm_sli, ws_sli, wt_sli;
};

struct ImagePlaneValues
{
    Complex wai, wa1i, wbi, wmi, wsi, wti;
};

struct AberrationCoefficients
{
    double  abn[49], ab4[49], cabn[7], abov[7], abo4[8], abon[8];
    Complex wabn[6][6][6], wab4[6][6][6], wabc[6];
    char    f1[6];
};

struct ParametersAtCorner
{
  double al, rb, rm, rs, rt, dvv,
         al2, al3, rm2, rm3, rs2,  rs3,  rt2,  rt3,  rb2,  rb3,
         a2m, a2s, a2t, a2b, am2, as2, at2, ab2, ams, amt, amb, ast, asb, atb,
         rm2s, rms2, rm2t, rmt2, rm2b, rmb2, rs2t, rst2, rs2b, rsb2, rt2b,
         rtb2, rmst, rmsb, rmtb, rstb;
};

struct AuxVariables
{
    int    j_ap, ap_test[21], j_zc[21], zc_test[21];
    double v_object, v_image;

    double zcr[21];
    double *bb, *bb1, *bb2, *bb3, *bb4;
    double *bm, *bm1, *bm2, *bm3, *bm4;
    double *v[51], *v1[51], *v2[51], *v3[51], *v4[51], *vm[51], *vm1[51];
    double *theta1;

    Complex *wspar1, *wspar2, *wint1, *wint2;
};

struct PlotConditionData
{
    double alpha, xb, yb, xm, ym, xs, ys, xt, yt, dfd,
           dvv0, dvv, vi, dvv_step, scale;
    int    nsb, ngrid, nring, ndot, nchro, nseed, kray, kbin, kbinm;
    String PlotType, PlotEffect, BeamShape, AutoScale;
};
//---------------------------------------------------------------------------

//  for FieldFEM

struct MeshLayout
{
    int    pot_output, symmetry, n_section;
    int    i1, j1, i2, j2;
    int    *ja, *ia, *iele, *ielea;

    string title, type, inc, data_line[251];
    int    section, data_line_count;
    int    n_pl, n_coil, n_el, n_diel, n_pot;
    int    *ln_start, *ln_end;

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
//---------------------------------------------------------------------------

//  for FieldBIO

struct PureDeflCoil
{
    double length, r1, r2, phi, turn;
    string type;
};
//---------------------------------------------------------------------------

//  For FieldCDM

struct DeflElectrode
{
    double z1, r1, z2, r2, theta1, theta2, vdef;
    int    m, n;
};
//---------------------------------------------------------------------------

//  for FieldBIO & FieldCDM

struct AxialParameters
{
    int    nj, symmetry;
    double z_range, zc;
    double* za;
};


//----------------------------------------------------------------------------
class TMDIChild : public TForm
{
__published:
    TListBox *ListBox1;
        TPanel *Panel3;
        TPanel *Panel4;
        TPanel *Panel5;
        TPanel *Panel6;
        TPopupMenu *RichEdit1_PopupMenu;
        TMenuItem *RichEdit1_FullScreen;
        TPopupMenu *RichEdit2_PopupMenu;
        TMenuItem *RichEdit2_FullScreen;
        TRichEdit *RichEdit2;
        TPopupMenu *Image2_PopupMenu;
        TMenuItem *Image2_ResetPicture;
        TMenuItem *Image2_Copy;
        TMenuItem *Image2_FullScreen;
        TMenuItem *N1;
        TMenuItem *N2;
        TPopupMenu *Image1_PopupMenu;
        TMenuItem *Image1_Copy;
        TMenuItem *N3;
        TMenuItem *Image1_FullScreen;
        TMenuItem *N4;
        TMenuItem *Image1_ResetPicture;
        TMenuItem *N5;
        TMenuItem *Image1_ViewSpoFile;
        TMenuItem *N6;
        TMenuItem *Image2_ViewSpoFile;
        TScrollBox *ScrollBox1;
        TPanel *Panel1;
        TScrollBox *ScrollBox2;
        TPanel *Panel2;
        TMenuItem *N7;
        TMenuItem *Image1_ZoomIn;
        TMenuItem *N8;
        TMenuItem *Image1_ZoomOut;
        TMenuItem *Image1_ZoomIn_H;
        TMenuItem *Image1_ZoomIn_V;
        TMenuItem *Image1_ZoomIn_HV;
        TMenuItem *N9;
        TMenuItem *N10;
        TMenuItem *N11;
        TMenuItem *Image2_ZoomIn;
        TMenuItem *N12;
        TMenuItem *Image2_ZoomOut;
        TMenuItem *Image2_ZoomIn_H;
        TMenuItem *N13;
        TMenuItem *Image2_ZoomIn_V;
        TMenuItem *N14;
        TMenuItem *Image2_ZoomIn_HV;
        TMenuItem *N15;
        TMenuItem *Image1_HomeView;
        TMenuItem *N16;
        TMenuItem *Image2_HomwView;
        TRichEdit *RichEdit1;
	void __fastcall FormClose(TObject *Sender, TCloseAction &Action);
    void __fastcall FormActivate(TObject *Sender);

    void __fastcall RichEdit1Change(TObject *Sender);
        void __fastcall Image1DblClick(TObject *Sender);
        void __fastcall Image2DblClick(TObject *Sender);
        void __fastcall RichEdit1_FullScreenClick(TObject *Sender);
        void __fastcall RichEdit1MouseMove(TObject *Sender,
          TShiftState Shift, int X, int Y);
        void __fastcall Image1MouseMove(TObject *Sender, TShiftState Shift,
          int X, int Y);
        void __fastcall RichEdit2_FullScreenClick(TObject *Sender);
        void __fastcall RichEdit2MouseMove(TObject *Sender,
          TShiftState Shift, int X, int Y);
        void __fastcall Image2MouseMove(TObject *Sender, TShiftState Shift,
          int X, int Y);
        void __fastcall RichEdit1KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall FormCreate(TObject *Sender);
        void __fastcall Image2_ResetPictureClick(TObject *Sender);
        void __fastcall Image2_FullScreenClick(TObject *Sender);
        void __fastcall Image1_FullScreenClick(TObject *Sender);
        void __fastcall Image1MouseDown(TObject *Sender,
          TMouseButton Button, TShiftState Shift, int X, int Y);
        void __fastcall Image1_CopyClick(TObject *Sender);
        void __fastcall Image2_CopyClick(TObject *Sender);
        void __fastcall Image2MouseDown(TObject *Sender,
          TMouseButton Button, TShiftState Shift, int X, int Y);
        void __fastcall Image1_ViewSpoFileClick(TObject *Sender);
        void __fastcall RichEdit1KeyUp(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall Image1_ResetPictureClick(TObject *Sender);
        void __fastcall Image1_ZoomOutClick(TObject *Sender);
        void __fastcall Image1_ZoomIn_HClick(TObject *Sender);
        void __fastcall Image1_ZoomIn_VClick(TObject *Sender);
        void __fastcall Image1_ZoomIn_HVClick(TObject *Sender);
        void __fastcall Image2_ZoomOutClick(TObject *Sender);
        void __fastcall Image2_ZoomIn_HClick(TObject *Sender);
        void __fastcall Image2_ZoomIn_VClick(TObject *Sender);
        void __fastcall Image2_ZoomIn_HVClick(TObject *Sender);
        void __fastcall Image1_HomeViewClick(TObject *Sender);
        void __fastcall Image2_HomwViewClick(TObject *Sender);
        void __fastcall ScrollBox1MouseWheelDown(TObject *Sender,
          TShiftState Shift, TPoint &MousePos, bool &Handled);
        void __fastcall ScrollBox1MouseWheelUp(TObject *Sender,
          TShiftState Shift, TPoint &MousePos, bool &Handled);
        void __fastcall ScrollBox2MouseWheelDown(TObject *Sender,
          TShiftState Shift, TPoint &MousePos, bool &Handled);
        void __fastcall ScrollBox2MouseWheelUp(TObject *Sender,
          TShiftState Shift, TPoint &MousePos, bool &Handled);
private:
    void __fastcall Resize_Panel(TPanel* Panel);
    void __fastcall Resize_RichEdit(TRichEdit* RichEdit);
    void __fastcall Resize_ScrollBox(TScrollBox* ScrollBox);

public:
    int n_section, Number_of_Electrodes, Harmonic_Order, FEMField_Done, AbCoeff_Done;
    double pot_ini[51], pot_fin[51], pot_step[51], Ele_Voltages[51];

    int Reset_Mesh_Picture, Reset_axf_Picture;
    int cct_present;

    double zl, zr, rb, rt;
    double zm_max, zm_min, zm_max_disp, zm_min_disp;
    double rm_max, rm_min, rm_max_disp, rm_min_disp;

    double z_max, z_min, z_max_disp, z_min_disp;
    double f_max, f_min, f_max_disp, f_min_disp;
    double f3_max, f3_min, f3_max_disp, f3_min_disp;

    EleLens *elens;
    MagLens *mlens;
    Deflector *maindef, *subdef, *tertdef;

    FocusConditionData                  focus;
    ColumnData                          column;
    FocusingAndDeflectionTypeData       type;
    ElectrodePotential                  epot;
    FILE*                               res_file;
    FILE*                               spo_file;
    FILE*                               log_file;

    FieldRegions            region;
    ImagingRegion           zoi;
    LensFields              lfield;
    DeflectionFields        dfield;
    ParaxialRays            rays;
    ParaxialProperties      parpro;
    ImagePlaneValues        image;
    AberrationCoefficients  abers;
    ParametersAtCorner      corn;
    AuxVariables            aux;
    PlotConditionData       IcsData;

    String DataType, LensDef, FocusStatus;
    String OutputResName, OutputIcsName, OutputSpoName, OutputLogName, DirName;
    String Error_Line;
    int    Sel_Start, Sel_Length;

    MeshLayout           mesh;
    NodeData*            node;
    LensDeflElement*     lens_pl;
    LensDeflElement*     lens_coil;
    LensDeflElement*     lens_el;
    LensDeflElement*     lens_diel;
    LensDeflElement*     defl_coil;
    LensDeflElement*     defl_fe;
    LensDeflElement*     defl_el;
    AxialFieldFunction*  AF;

    PureDeflCoil*        coil;
    DeflElectrode*       electrode;
    AxialParameters      coor;


    FILE*                af_file;
    FILE*                pot_file;
    FILE*                cct_file;
    FILE*                of_file;

    FILE*                MVW1_file;
    FILE*                MVW2_file;

    TImage *Image1, *Image2;
    int Panel1_Width0, Panel1_Height0, Panel2_Width0, Panel2_Height0;
    double Zoom1_H, Zoom1_V, Zoom2_H, Zoom2_V;
    int Zoom1_Pos_X, Zoom1_Pos_Y, Zoom2_Pos_X, Zoom2_Pos_Y;
    int ErrorLineHighlight;

//  HL 4/3/05
    String ComboBox1_Text, ComboBox2_Text, ComboBox3_Text,
           Edit1_Text, Edit2_Text, Edit3_Text, Edit4_Text, Edit5_Text, Edit6_Text, Edit7_Text, Edit8_Text, Edit9_Text,
           Edit13_Text, Edit14_Text, Edit15_Text, Edit16_Text, Edit17_Text;

    bool   Label15_Enabled, Edit11_Enabled, UpDown2_Enabled,
           Label6_Visible,  Edit4_Visible,  Edit5_Visible,
           Label11_Visible, Label7_Visible, Edit6_Visible, Edit7_Visible, Label12_Visible,
           Label8_Visible,  Edit8_Visible,  Edit9_Visible, Label13_Visible, Label22_Visible, Label23_Visible,
           CheckBox1_Checked, Label17_Visible, Edit13_Visible;

    virtual __fastcall TMDIChild(TComponent *Owner);

    void __fastcall Allocate_Memory_of_AberCOM(int ipass);
    void __fastcall Free_AberCOM_Memory(int ipass);
    void __fastcall Create_Dynamic_Image1();
    void __fastcall Free_Dynamic_Image1();
    void __fastcall Create_Dynamic_Image2();
    void __fastcall Free_Dynamic_Image2();
};
//---------------------------------------------------------------------------
extern PACKAGE TMDIChild *InputData[1001];
//----------------------------------------------------------------------------
#endif
