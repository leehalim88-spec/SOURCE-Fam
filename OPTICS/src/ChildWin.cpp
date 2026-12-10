//---------------------------------------------------------------------
#include <vcl.h>
#pragma hdrstop
#include "AberMain.h"
#include "AberIO.h"
#include "FieldFEM.h"
#include "ChildWin.h"
#include "potCOM.h"
#include "DynaEDForm.h"
#include "DynaForm.h"
#include "Display.h"
#include "InputEdit.h"
#include "PlotIcs.h"
#include "ResetPic.h"
#include "Unit_Overall.h"
#include "plot.h"
#include "GUIPlot.h"

//---------------------------------------------------------------------
#pragma resource "*.dfm"

TMDIChild *InputData[1001];

//---------------------------------------------------------------------

__fastcall TMDIChild::TMDIChild(TComponent *Owner)
	: TForm(Owner)
{
    n_section = 0;
    Number_of_Electrodes = 0;
    Harmonic_Order = 0;
    FEMField_Done = 0;
    AbCoeff_Done = 0;
    cct_present = 0;

    for(int i=0; i <= 50; ++i)
    {
        pot_ini[i] = 0.0;
        pot_fin[i] = 0.0;
        pot_step[i] = 0.0;
        Ele_Voltages[i] = 0.0;
    }

    Reset_Mesh_Picture = Reset_axf_Picture = 0;

    zm_max = zm_min = zm_max_disp = zm_min_disp = 0.0;
    rm_max = rm_min = rm_max_disp = rm_min_disp = 0.0;

    z_max = z_min = z_max_disp = z_min_disp = 0.0;
    f_max = f_min = f_max_disp = f_min_disp = 0.0;
    f3_max = f3_min = f3_max_disp = f3_min_disp = 0.0;


    DataType = "";
    LensDef  = "";
    FocusStatus = "";
    OutputResName = "";
    OutputIcsName = "";
    OutputSpoName = "";
    OutputLogName = "";
    DirName = "";
    Error_Line = "";

    elens = 0;
    mlens = 0;
    maindef = 0;
    subdef  = 0;
    tertdef = 0;

    lfield.va  = 0;
    lfield.va1 = 0;
    lfield.va2 = 0;
    lfield.va3 = 0;
    lfield.va4 = 0;
    lfield.vm  = 0;
    lfield.vm1 = 0;
    lfield.b   = 0;
    lfield.b1  = 0;
    lfield.b2  = 0;
    lfield.b3  = 0;
    lfield.bm  = 0;

    dfield.wd1 = 0;
    dfield.wd3 = 0;
    dfield.wf1 = 0;
    dfield.wf3 = 0;
    dfield.wh1 = 0;
    dfield.wh3 = 0;
    dfield.wd1c= 0;
    dfield.wd3c= 0;
    dfield.wf1c= 0;
    dfield.wf3c= 0;
    dfield.wh1c= 0;
    dfield.wh3c= 0;

    rays.z   = 0;
    rays.zm  = 0;
    rays.h   = 0;
    rays.ra  = 0;
    rays.ra1 = 0;
    rays.rb  = 0;
    rays.rb1 = 0;
    rays.rb_display  = 0;
    rays.rb1_display = 0;
    rays.ra_ini   = 0;
    rays.ra1_ini  = 0;

    rays.wa = 0;
    rays.wb = 0;
    rays.wm = 0;
    rays.ws = 0;
    rays.wt = 0;
    rays.wac= 0;
    rays.wbc= 0;
    rays.wmc= 0;
    rays.wsc= 0;
    rays.wtc= 0;
    for(int j=0; j < 6; ++j) rays.wray[j] = 0;

    parpro.theta = 0;

    aux.bb = 0;
    aux.bb1 = 0;
    aux.bb2 = 0;
    aux.bb3 = 0;
    aux.bb4 = 0;
    aux.bm = 0;
    aux.bm1 = 0;
    aux.bm2 = 0;
    aux.bm3 = 0;
    aux.bm4 = 0;

    for(int j=0; j <= 50; ++j)
    {
        aux.v[j] = 0;
        aux.v1[j] = 0;
        aux.v2[j] = 0;
        aux.v3[j] = 0;
        aux.v4[j] = 0;

        aux.vm[j] = 0;
        aux.vm1[j] = 0;
    }

    aux.theta1 = 0;
    aux.wspar1 = 0;
    aux.wspar2 = 0;
    aux.wint1  = 0;
    aux.wint2  = 0;

    Image1 = 0;
    Image2 = 0;
    Zoom1_H = 1.0;
    Zoom1_V = 1.0;
    Zoom2_H = 1.0;
    Zoom2_V = 1.0;

    ErrorLineHighlight = 1;

    ComboBox1_Text = "";
}
//---------------------------------------------------------------------
void __fastcall TMDIChild::FormClose(TObject *Sender, TCloseAction &Action)
{
    int i, j, input_close;
    String message, caption;

    input_close = 0;

    input_close  = OpticsAber->FindIndexOfActiveFile();

    if(input_close)
    {
        if( InputData[input_close]->RichEdit1->Modified )
        {
            message = InputData[input_close]->Caption;
            message += " has changed. Save changes?";

            int result = Application->MessageBox(message.c_str(),
                        "Optics", MB_YESNOCANCEL);

            if(result == IDYES)
                InputData[input_close]->RichEdit1->Lines->SaveToFile
                (InputData[input_close]->Caption);

            if(result == IDCANCEL)
            {
                Action = caNone;
                return;
            }
        }
    }

    Action = caFree;

    if(input_close)
        InputData[input_close] = NULL;
}
//---------------------------------------------------------------------
void __fastcall TMDIChild::FormActivate(TObject *Sender)
{
    if(FocusStatus == "OK")
     OpticsAber->UpTo3rdOrder->Enabled = true;
    else
     OpticsAber->UpTo3rdOrder->Enabled = false;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::RichEdit1Change(TObject *Sender)
{
    if(FocusStatus != "")
    {
        FocusStatus = "";
        OpticsAber->UpTo3rdOrder->Enabled = false;
        OpticsAber->AberrationEffect->Enabled = false;
    }
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image1DblClick(TObject *Sender)
{
/*
    int i, dot_pos;
    String afname;

    if(Panel1->Caption == "FEM")
    {
        AI = OpticsAber->FindIndexOfActiveFile();

        for(i=0; i < RichEdit1->Lines->Count; ++i)
                mesh.data_line[i] = Trim(RichEdit1->Lines->Strings[i]).c_str();

        mesh.data_line_count = RichEdit1->Lines->Count;

        Plot_FEM_Mesh(DisplayForm->Image1, 1);
    }
    else if(Panel1->Caption == "BIO")
    {
        AI = OpticsAber->FindIndexOfActiveFile();

        for(i=0; i < RichEdit1->Lines->Count; ++i)
                mesh.data_line[i] = Trim(RichEdit1->Lines->Strings[i]).c_str();

        mesh.data_line_count = RichEdit1->Lines->Count;

        Plot_BIO_Deflector(DisplayForm->Image1, 1);
    }
    else if(Panel1->Caption == "CDM")
    {
        AI = OpticsAber->FindIndexOfActiveFile();

        for(i=0; i < RichEdit1->Lines->Count; ++i)
                mesh.data_line[i] = Trim(RichEdit1->Lines->Strings[i]).c_str();

        mesh.data_line_count = RichEdit1->Lines->Count;

        Plot_CDM_Deflector(DisplayForm->Image1, 1);
    }
    else if(Panel1->Caption == "AXF")
    {
                dot_pos  = Caption.Pos('.');

                 if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("V1(") )
                 {
                         afname   = Caption.Delete(dot_pos+1, 3) + "axv";
                         Plot_Original_Fields(DisplayForm->Image1, RichEdit1, afname, "Electrostatic Unit Potential", 1, 1);
                 }
                 else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("B(") )
                 {
                         afname   = Caption.Delete(dot_pos+1, 3) + "axb";
                         Plot_Original_Fields(DisplayForm->Image1, RichEdit1, afname, "Magnetic Lens Flux Density", 2, 1);
                 }
                 else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("D1(") )
                 {
                         afname   = Caption.Delete(dot_pos+1, 3) + "axd";
                         Plot_Original_Fields(DisplayForm->Image1, RichEdit1, afname, "Magnetic Deflection Field", 3, 1);
                 }
                 else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("F1(") )
                 {
                         afname   = Caption.Delete(dot_pos+1, 3) + "axf";
                         Plot_Original_Fields(DisplayForm->Image1, RichEdit1, afname, "Electrostatic Deflection Field", 4, 1);
                 }
    }
    else if(Panel1->Caption == "COLUMN")
    {
        AI = OpticsAber->FindIndexOfActiveFile();

        OpticsAber->PreSetup();

        Plot_Column_Configuration(DisplayForm->Image1, "Column Configuration", 12, 1);
    }


    DisplayForm->Caption = Panel5->Caption;
    DisplayForm->ShowModal();
*/
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image2DblClick(TObject *Sender)
{
/*
    String afname, ext, caption;
    int dot_pos, ID;

    if(Panel2->Caption == "AXIAL FIELD")
    {
      if(OpticsAber->ELens->Enabled == true)
      {
        ext = "axv";
        caption = "Electrostatic Unit Potential";
        ID = 1;
      }
      else if(OpticsAber->MLens->Enabled == true)
      {
        ext = "axb";
        caption = "Magnetic Lens Flux Density";
        ID = 2;
      }
      else if(OpticsAber->MDef->Enabled == true)
      {
        ext = "axd";
        caption = "Magnetic Deflection Field";
        ID = 3;
      }
      else if(OpticsAber->EDef->Enabled == true)
      {
        ext = "axf";
        caption = "Electrostatic Deflection Field";
        ID = 4;
      }

      dot_pos  = Caption.Pos('.');
      afname   = Caption.Delete(dot_pos+1, 3) + ext;

      Plot_Original_Fields(DisplayForm->Image1, RichEdit2, afname, caption, ID, 1);
    }
    else if(Panel2->Caption == "EQUI POT")
    {
        int    i, dot_pos;
        String pot_filename;

        for(i=0; i < RichEdit1->Lines->Count; ++i)
                mesh.data_line[i] = Trim(RichEdit1->Lines->Strings[i]).c_str();

        mesh.data_line_count = RichEdit1->Lines->Count;

        Set_FEM_Mesh();

        dot_pos = Caption.Pos('.');
        pot_filename = Caption.Delete(dot_pos+1, 3) + "pot";

        pot_file = fopen(pot_filename.c_str(), "r");

        if(LensDef == "Lens Electrode")
                Compute_Elens_Potential(Number_of_Electrodes, Ele_Voltages);
        else if (LensDef.Pos("Def"))
        {
            if(LensDef.Pos("Def Coil"))
                Compute_Def_Potential(mesh.n_coil, Harmonic_Order);
            else
                Compute_Def_Potential(1, Harmonic_Order);
        }
        else
            Compute_Mlens_Potential();

        mesh.n_section = n_section;
        for(int i=1; i <= n_section;  ++i)
        {
                mesh.pot_ini [i] = pot_ini [i];
                mesh.pot_fin [i] = pot_fin [i];
                mesh.pot_step[i] = pot_step[i];
        }

        Plot_EquiPot_Lines(DisplayForm->Image1, 1);

        fclose(pot_file);
    }
    else if(Panel2->Caption == "EL_FIELD")
    {

        Plot_Field_and_Rays(DisplayForm->Image1, "Electrostatic Lens Potential", 1, 1);
    }
    else if(Panel2->Caption == "ML_FIELD")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Magnetic Lens Flux Density", 2, 1);
    }
    else if(Panel2->Caption == "MD_FIELD")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Main Deflection Field", 3, 1);
    }
    else if(Panel2->Caption == "SD_FIELD")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Sub Deflection Field", 4, 1);
    }
    else if(Panel2->Caption == "TD_FIELD")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Tertiary Deflection Field", 5, 1);
    }
    else if(Panel2->Caption == "FOCUS_RAY")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Paraxial Focusing Ray", 6, 1);
    }
    else if(Panel2->Caption == "MD_RAY")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Main Deflection Ray", 7, 1);
    }
    else if(Panel2->Caption == "SD_RAY")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Sub Deflection Ray", 8, 1);
    }
    else if(Panel2->Caption == "TD_RAY")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Tertiary Deflection Ray", 9, 1);
    }
    else if(Panel2->Caption == "SPOTS" || Panel2->Caption == "CURRENT")
    {
        IcsForm->Plot_Aberration_Effect(DisplayForm->Image1, 1);
    }

    DisplayForm->Caption = Panel6->Caption;
    DisplayForm->ShowModal();
*/
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::RichEdit1_FullScreenClick(TObject *Sender)
{
        int i;

        EditForm->RichEdit1->Clear();
        for(i=0; i < RichEdit1->Lines->Count; ++i)
        {
                EditForm->RichEdit1->Lines->Add(RichEdit1->Lines->Strings[i]);
        }

        Sort_Out_Input_Lines(EditForm->RichEdit1, 0);

        EditForm->RichEdit1->Modified = false;

        Highlight_Error_Line(EditForm->RichEdit1, 0);

        EditForm->RichEdit1->ReadOnly = false;
        EditForm->Caption = Panel3->Caption;
        EditForm->ShowModal();
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::RichEdit2_FullScreenClick(TObject *Sender)
{
        int i;

        EditForm->RichEdit1->Clear();
        for(i=0; i < RichEdit2->Lines->Count; ++i)
        {
                EditForm->RichEdit1->Lines->Add(RichEdit2->Lines->Strings[i]);
        }

        EditForm->RichEdit1->ReadOnly = true;
        EditForm->Caption = Panel4->Caption;
        EditForm->ShowModal();
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::RichEdit1MouseMove(TObject *Sender,
      TShiftState Shift, int X, int Y)
{
        RichEdit1_FullScreen->Enabled = true;
        RichEdit2_FullScreen->Enabled = false;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::RichEdit2MouseMove(TObject *Sender,
      TShiftState Shift, int X, int Y)
{
        RichEdit1_FullScreen->Enabled = false;
        RichEdit2_FullScreen->Enabled = true;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::RichEdit1KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        int StartPos, ToEnd, FoundAt, FoundAt1, SelStart;

        if(RichEdit1->ReadOnly == true) return;

        if(Key == VK_LEFT || Key == VK_UP || Key == VK_RIGHT || Key == VK_DOWN ||
           Key == VK_PRIOR || Key == VK_NEXT || Key == VK_END || Key == VK_HOME || Key == VK_CONTROL) return;

        if(Panel5->Visible == true)
        {
                Image1->Enabled = false;
                Image1->Transparent = true;
        }


        if(Panel6->Visible == true)
        {
                Image2->Enabled = false;
                Image2->Transparent = true;
        }

        RichEdit2->Enabled = false;

        if(Error_Line != "" && RichEdit1->SelStart >= Sel_Start && RichEdit1->SelStart <= Sel_Start+Sel_Length)
        {
                StartPos = 0;

                ToEnd = RichEdit1->Text.Length() - StartPos;

                FoundAt = RichEdit1->FindText(Error_Line, StartPos, ToEnd, TSearchTypes() >> stMatchCase);

                if (FoundAt != -1)
                {
                        SelStart = RichEdit1->SelStart;
                        RichEdit1->SelStart = FoundAt;
                        RichEdit1->SelLength = Sel_Length;
                        RichEdit1->SelAttributes->Color = clWindowText;
                        RichEdit1->SelLength = 0;

                        Error_Line = "";
                        RichEdit1->SelStart = SelStart;
                }
        }

//  HL 4/3/05
        if(DataType == "ABER")
        {
                OpticsAber->AberrationEffect->Enabled  = false;
                FocusStatus = "";
        }
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Allocate_Memory_of_AberCOM(int ipass)
{
    int k;

    if(ipass == 1)
    {
        rays.z      = new double[column.nj+1];
        rays.zm     = new double[column.nj+1];
    }

    rays.h      = new double[  column.nj+1];
    rays.ra     = new double[  column.nj+1];
    rays.ra1    = new double[  column.nj+1];
    rays.rb     = new double[  column.nj+1];
    rays.rb1    = new double[  column.nj+1];
    rays.rb_display  = new double[column.nj+1];
    rays.rb1_display = new double[column.nj+1];

    rays.wa     = new Complex[3*  column.nj+1];
    rays.wb     = new Complex[3*  column.nj+1];
    rays.ra_ini = new double[column.nj+1];
    rays.ra1_ini= new double[column.nj+1];
    rays.wm     = new Complex[3*column.nj+1];
    rays.ws     = new Complex[3*column.nj+1];
    rays.wt     = new Complex[3*column.nj+1];
    rays.wac    = new Complex[3*column.nj+1];
    rays.wbc    = new Complex[3*column.nj+1];
    rays.wmc    = new Complex[3*column.nj+1];
    rays.wsc    = new Complex[3*column.nj+1];
    rays.wtc    = new Complex[3*column.nj+1];

    for(int j=0; j < 6; ++j)
        rays.wray[j] = new Complex[3*column.nj+1];

    aux.bb  = new double[column.nj+1];
    aux.bb1 = new double[column.nj+1];
    aux.bb2 = new double[column.nj+1];
    aux.bb3 = new double[column.nj+1];
    aux.bb4 = new double[column.nj+1];
    aux.bm  = new double[column.nj+1];
    aux.bm1 = new double[column.nj+1];
    aux.bm2 = new double[column.nj+1];
    aux.bm3 = new double[column.nj+1];
    aux.bm4 = new double[column.nj+1];

    for(k=0; k <= 50; ++k)
    {
     aux.v[k]  = new double[column.nj+1];
     aux.v1[k] = new double[column.nj+1];
     aux.v2[k] = new double[column.nj+1];
     aux.v3[k] = new double[column.nj+1];
     aux.v4[k] = new double[column.nj+1];

     aux.vm[k] = new double[column.nj+1];
     aux.vm1[k]= new double[column.nj+1];
    }

    aux.theta1  = new double [column.nj+1];
    aux.wspar1  = new Complex[column.nj+1];
    aux.wspar2  = new Complex[column.nj+1];
    aux.wint1   = new Complex[column.nj+1];
    aux.wint2   = new Complex[column.nj+1];

    lfield.b    = new double[column.nj+1];
    lfield.b1   = new double[column.nj+1];
    lfield.b2   = new double[column.nj+1];
    lfield.b3   = new double[column.nj+1];
    lfield.va   = new double[column.nj+1];
    lfield.va1  = new double[column.nj+1];
    lfield.va2  = new double[column.nj+1];
    lfield.va3  = new double[column.nj+1];
    lfield.va4  = new double[column.nj+1];
    lfield.vm   = new double[column.nj+1];
    lfield.vm1  = new double[column.nj+1];
    lfield.bm   = new double[column.nj+1];

    dfield.wd1  = new Complex[column.nj+1];
    dfield.wd3  = new Complex[column.nj+1];
    dfield.wf1  = new Complex[column.nj+1];
    dfield.wf3  = new Complex[column.nj+1];
    dfield.wh1  = new Complex[column.nj+1];
    dfield.wh3  = new Complex[column.nj+1];
    dfield.wd1c = new Complex[column.nj+1];
    dfield.wd3c = new Complex[column.nj+1];
    dfield.wf1c = new Complex[column.nj+1];
    dfield.wf3c = new Complex[column.nj+1];
    dfield.wh1c = new Complex[column.nj+1];
    dfield.wh3c = new Complex[column.nj+1];

    parpro.theta = new double[  column.nj+1];
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Free_AberCOM_Memory(int ipass)
{
    int k;

    if(ipass == 1)
    {
        delete[] rays.z;
        delete[] rays.zm;
    }

    delete[] aux.bb;
    delete[] aux.bb1;
    delete[] aux.bb2;
    delete[] aux.bb3;
    delete[] aux.bb4;
    delete[] aux.bm;
    delete[] aux.bm1;
    delete[] aux.bm2;
    delete[] aux.bm3;
    delete[] aux.bm4;

    for(k=0; k <= 50; ++k)
    {
        delete[] aux.v[k];
        delete[] aux.v1[k];
        delete[] aux.v2[k];
        delete[] aux.v3[k];
        delete[] aux.v4[k];

        delete[] aux.vm[k];
        delete[] aux.vm1[k];
    }

    delete[] aux.theta1;
    delete[] aux.wspar1;
    delete[] aux.wspar2;
    delete[] aux.wint1;
    delete[] aux.wint2;

    delete[] lfield.va;
    delete[] lfield.va1;
    delete[] lfield.va2;
    delete[] lfield.va3;
    delete[] lfield.va4;
    delete[] lfield.vm;
    delete[] lfield.vm1;
    delete[] lfield.b;
    delete[] lfield.b1;
    delete[] lfield.b2;
    delete[] lfield.b3;
    delete[] lfield.bm;

    delete[] dfield.wd1;
    delete[] dfield.wd3;
    delete[] dfield.wf1;
    delete[] dfield.wf3;
    delete[] dfield.wh1;
    delete[] dfield.wh3;
    delete[] dfield.wd1c;
    delete[] dfield.wd3c;
    delete[] dfield.wf1c;
    delete[] dfield.wf3c;
    delete[] dfield.wh1c;
    delete[] dfield.wh3c;

    delete[] rays.h;
    delete[] rays.ra;
    delete[] rays.ra1;
    delete[] rays.rb;
    delete[] rays.rb1;
    delete[] rays.rb_display;
    delete[] rays.rb1_display;
    delete[] rays.ra_ini;
    delete[] rays.ra1_ini;

    delete[] rays.wa;
    delete[] rays.wb;
    delete[] rays.wm;
    delete[] rays.ws;
    delete[] rays.wt;
    delete[] rays.wac;
    delete[] rays.wbc;
    delete[] rays.wmc;
    delete[] rays.wsc;
    delete[] rays.wtc;
    for(int k=0; k < 6; ++k) delete[] rays.wray[k];

    delete[] parpro.theta;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::FormCreate(TObject *Sender)
{
        pixel_scale = 512.0/(double)Panel1->Width;

        // re-scale screen display
        ratio_h = (double)Screen->Height/768.0*pixel_scale;
        ratio_w = (double)Screen->Width/1024.0*pixel_scale;

        Resize_Panel(Panel1);
        Resize_Panel(Panel2);
        Resize_Panel(Panel3);
        Resize_Panel(Panel4);
        Resize_Panel(Panel5);
        Resize_Panel(Panel6);

        Panel1_Width0 = Panel1->Width;
        Panel1_Height0 = Panel1->Height;
        Panel2_Width0 = Panel2->Width;
        Panel2_Height0 = Panel2->Height;

        Resize_RichEdit(RichEdit1);
        Resize_RichEdit(RichEdit2);

        Resize_ScrollBox(ScrollBox1);
        Resize_ScrollBox(ScrollBox2);

        ListBox1->Width  = (int)(ratio_w * ListBox1->Width);
        ListBox1->Height = (int)(ratio_h * ListBox1->Height);
        ListBox1->Top    = (int)(ratio_h * ListBox1->Top);
        ListBox1->Left   = (int)(ratio_w * ListBox1->Left);
        ListBox1->Font->Size  = (int)(ratio_w * ListBox1->Font->Size);
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Resize_Panel(TPanel* Panel)
{
        Panel->Width  = (int)(ratio_w * Panel->Width);
        Panel->Height = (int)(ratio_h * Panel->Height);
        Panel->Top    = (int)(ratio_h * Panel->Top);
        Panel->Left   = (int)(ratio_w * Panel->Left);
//        Panel->Font->Size  = (int)(ratio_w * Panel->Font->Size);
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Resize_RichEdit(TRichEdit* RichEdit)
{
        RichEdit->Width  = (int)(ratio_w * RichEdit->Width);
        RichEdit->Height = (int)(ratio_h * RichEdit->Height);
        RichEdit->Top    = (int)(ratio_h * RichEdit->Top);
        RichEdit->Left   = (int)(ratio_w * RichEdit->Left);
        RichEdit->PlainText = false;
        RichEdit->Font->Size  = (int)(ratio_w * RichEdit->Font->Size);
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Resize_ScrollBox(TScrollBox* ScrollBox)
{
        ScrollBox->Width  = (int)(ratio_w * ScrollBox->Width);
        ScrollBox->Height = (int)(ratio_h * ScrollBox->Height);
        ScrollBox->Top    = (int)(ratio_h * ScrollBox->Top);
        ScrollBox->Left   = (int)(ratio_w * ScrollBox->Left);
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image2_ResetPictureClick(TObject *Sender)
{
        char zmin[11], zmax[11];
        char fmin[11], fmax[11];
        char f3min[11], f3max[11];

        if(Panel2->Caption == "AXIAL FIELD")
        {
          sprintf(zmin, "%10.4e", z_min_disp*1.0e3);
          sprintf(zmax, "%10.4e", z_max_disp*1.0e3);
          ResetPicture->Edit5->Text = zmin;
          ResetPicture->Edit6->Text = zmax;

          sprintf(fmin, "%10.4e", f_min_disp);
          sprintf(fmax, "%10.4e", f_max_disp);
          ResetPicture->Edit1->Text = fmin;
          ResetPicture->Edit2->Text = fmax;

          if(   Panel4->Caption.Pos(".axd") || Panel4->Caption.Pos(".AXD")
             || Panel4->Caption.Pos(".axf") || Panel4->Caption.Pos(".AXF") )
          {
                ResetPicture->Label1->Caption ="First-order harmonic";
                ResetPicture->Label2->Caption ="Third-order harmonic";

                sprintf(f3min, "%10.4e", f3_min_disp);
                sprintf(f3max, "%10.4e", f3_max_disp);
                ResetPicture->Edit3->Text = f3min;
                ResetPicture->Edit4->Text = f3max;

                ResetPicture->Label2->Visible = true;
                ResetPicture->Edit3->Visible = true;
                ResetPicture->Edit4->Visible = true;
          }
          else
          {

                if(Panel4->Caption.Pos(".axb") || Panel4->Caption.Pos(".AXB"))
                        ResetPicture->Label1->Caption ="Magnetic flux density";

                if(Panel4->Caption.Pos(".axv") || Panel4->Caption.Pos(".AXV"))
                        ResetPicture->Label1->Caption ="Electrostatic scalar potential";

                ResetPicture->Label2->Visible = false;
                ResetPicture->Edit3->Visible = false;
                ResetPicture->Edit4->Visible = false;
          }
        }

        ResetPicture->ShowModal();
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image2_FullScreenClick(TObject *Sender)
{
    String afname, ext, caption;
    int dot_pos, ID;
    int FS = 1;

    GUIInit(FS);

    if(Panel2->Caption == "AXIAL FIELD")
    {
      if(OpticsAber->ELens->Enabled == true)
      {
        if(UnitOverall_Form->Overall_RadioButton->Checked)
        {
         ext = "oxv";
         caption = "Electrostatic Overall Potential";
         ID = 10;
        }
        else
        {
         ext = "axv";
         caption = "Electrostatic Unit Potential";
         ID = 1;
        }
      }
      else if(OpticsAber->MLens->Enabled == true)
      {
        ext = "axb";
        caption = "Magnetic Lens Flux Density";
        ID = 2;
      }
      else if(OpticsAber->MDef->Enabled == true)
      {
        ext = "axd";
        caption = "Magnetic Deflection Field";
        ID = 3;
      }
      else if(OpticsAber->EDef->Enabled == true)
      {
        ext = "axf";
        caption = "Electrostatic Deflection Field";
        ID = 4;
      }

      dot_pos  = Caption.Pos('.');
      afname   = Caption.Delete(dot_pos+1, 3) + ext;

      Plot_Original_Fields(DisplayForm->Image1, RichEdit2, afname, caption, ID, 1, FS);
    }
    else if(Panel2->Caption == "EQUI POT")
    {
        int    i, dot_pos;
        String pot_filename;

        for(i=0; i < RichEdit1->Lines->Count; ++i)
                mesh.data_line[i] = Trim(RichEdit1->Lines->Strings[i]).c_str();

        mesh.data_line_count = RichEdit1->Lines->Count;

        Set_FEM_Mesh();

        dot_pos = Caption.Pos('.');
        pot_filename = Caption.Delete(dot_pos+1, 3) + "pot";

        pot_file = fopen(pot_filename.c_str(), "r");

        if(LensDef == "Lens Electrode")
                Compute_Elens_Potential(Number_of_Electrodes, Ele_Voltages);
        else if (LensDef.Pos("Def"))
        {
            if(LensDef.Pos("Def Coil"))
                Compute_Def_Potential(mesh.n_coil, Harmonic_Order);
            else
                Compute_Def_Potential(1, Harmonic_Order);
        }
        else
            Compute_Mlens_Potential();

        mesh.n_section = n_section;
        for(int i=1; i <= n_section;  ++i)
        {
                mesh.pot_ini [i] = pot_ini [i];
                mesh.pot_fin [i] = pot_fin [i];
                mesh.pot_step[i] = pot_step[i];
        }

        Plot_EquiPot_Lines(DisplayForm->Image1, 1, FS);

        fclose(pot_file);
    }
    else if(Panel2->Caption == "EL_FIELD")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Electrostatic Lens Potential", 1, 1, FS);
    }
    else if(Panel2->Caption == "ML_FIELD")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Magnetic Lens Flux Density", 2, 1, FS);
    }
    else if(Panel2->Caption == "MD_FIELD")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Main Deflection Field", 3, 1, FS);
    }
    else if(Panel2->Caption == "SD_FIELD")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Sub Deflection Field", 4, 1, FS);
    }
    else if(Panel2->Caption == "TD_FIELD")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Tertiary Deflection Field", 5, 1, FS);
    }
    else if(Panel2->Caption == "FOCUS_RAY")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Paraxial Focusing Ray", 6, 1, FS);
    }
    else if(Panel2->Caption == "MD_RAY")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Main Deflection Ray", 7, 1, FS);
    }
    else if(Panel2->Caption == "SD_RAY")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Sub Deflection Ray", 8, 1, FS);
    }
    else if(Panel2->Caption == "TD_RAY")
    {
        Plot_Field_and_Rays(DisplayForm->Image1, "Tertiary Deflection Ray", 9, 1, FS);
    }
    else if(Panel2->Caption == "SPOTS" || Panel2->Caption == "CURRENT")
    {
        IcsForm->Plot_Aberration_Effect(DisplayForm->Image1, 1, FS);
    }

//    DisplayForm->Caption = Panel6->Caption;
//    DisplayForm->ShowModal();

    GUIFin(FS);
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image1_FullScreenClick(TObject *Sender)
{
    int i, dot_pos;
    int FS = 1;
    String afname;

    GUIInit(FS);

    if(Panel1->Caption == "FEM")
    {
        AI = OpticsAber->FindIndexOfActiveFile();

        for(i=0; i < RichEdit1->Lines->Count; ++i)
                mesh.data_line[i] = Trim(RichEdit1->Lines->Strings[i]).c_str();

        mesh.data_line_count = RichEdit1->Lines->Count;

        Plot_FEM_Mesh(DisplayForm->Image1, 1, FS);
    }
    else if(Panel1->Caption == "BIO")
    {
        AI = OpticsAber->FindIndexOfActiveFile();

        for(i=0; i < RichEdit1->Lines->Count; ++i)
                mesh.data_line[i] = Trim(RichEdit1->Lines->Strings[i]).c_str();

        mesh.data_line_count = RichEdit1->Lines->Count;

        Plot_BIO_Deflector(DisplayForm->Image1, 1, FS);
    }
    else if(Panel1->Caption == "CDM")
    {
        AI = OpticsAber->FindIndexOfActiveFile();

        for(i=0; i < RichEdit1->Lines->Count; ++i)
                mesh.data_line[i] = Trim(RichEdit1->Lines->Strings[i]).c_str();

        mesh.data_line_count = RichEdit1->Lines->Count;

        Plot_CDM_Deflector(DisplayForm->Image1, 1, FS);
    }
    else if(Panel1->Caption == "AXF")
    {
                dot_pos  = Caption.Pos('.');

                 if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("V1(") )
                 {
                         afname   = Caption.Delete(dot_pos+1, 3) + "axv";
                         Plot_Original_Fields(DisplayForm->Image1, RichEdit1, afname, "Electrostatic Unit Potential", 1, 1, FS);
                 }
                 else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("B(") )
                 {
                         afname   = Caption.Delete(dot_pos+1, 3) + "axb";
                         Plot_Original_Fields(DisplayForm->Image1, RichEdit1, afname, "Magnetic Lens Flux Density", 2, 1, FS);
                 }
                 else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("D1(") )
                 {
                         afname   = Caption.Delete(dot_pos+1, 3) + "axd";
                         Plot_Original_Fields(DisplayForm->Image1, RichEdit1, afname, "Magnetic Deflection Field", 3, 1, FS);
                 }
                 else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("F1(") )
                 {
                         afname   = Caption.Delete(dot_pos+1, 3) + "axf";
                         Plot_Original_Fields(DisplayForm->Image1, RichEdit1, afname, "Electrostatic Deflection Field", 4, 1, FS);
                 }
    }
    else if(Panel1->Caption == "COLUMN")
    {
        AI = OpticsAber->FindIndexOfActiveFile();

        if(InputData[AI]->FocusStatus != "OK") OpticsAber->PreSetup();

        Plot_Column_Configuration(DisplayForm->Image1, "Column Configuration", 12, 1, FS);
    }
    else if(Panel1->Caption == "SPOTS" || Panel1->Caption == "CURRENT")
    {
        AI = OpticsAber->FindIndexOfActiveFile();

        IcsForm->Plot_Aberration_Effect(DisplayForm->Image1, 1, FS);
    }


//    DisplayForm->Caption = Panel5->Caption;
//    DisplayForm->ShowModal();

    GUIFin(FS);

}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image1_CopyClick(TObject *Sender)
{
    WORD AFormat;
    unsigned int AData;
    HPALETTE APalette;

    TPicture* plt;

    //---- copy selection to clipboard ----

    plt = Image1->Picture;

    plt->SaveToClipboardFormat(AFormat, AData, APalette);

    TClipboard *pClip = Clipboard(); // don�t clear the clipboard

    pClip->SetAsHandle(AFormat, AData);
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image2_CopyClick(TObject *Sender)
{
    WORD AFormat;
    unsigned int AData;
    HPALETTE APalette;

    TPicture* plt;

    //---- copy selection to clipboard ----

    plt = Image2->Picture;

    plt->SaveToClipboardFormat(AFormat, AData, APalette);

    TClipboard *pClip = Clipboard(); // don�t clear the clipboard

    pClip->SetAsHandle(AFormat, AData);

}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image1_ViewSpoFileClick(TObject *Sender)
{
        EditForm->RichEdit1->Lines->LoadFromFile(InputData[AI]->OutputSpoName);

        EditForm->RichEdit1->ReadOnly = true;

        EditForm->Caption = InputData[AI]->OutputSpoName;

        EditForm->ShowModal();
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::RichEdit1KeyUp(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        int StartPos, ToEnd, FoundAt, FoundAt1, SelStart;

        if(RichEdit1->ReadOnly == true) return;

        if(Key == VK_LEFT || Key == VK_UP || Key == VK_RIGHT || Key == VK_DOWN ||
           Key == VK_PRIOR || Key == VK_NEXT || Key == VK_END || Key == VK_HOME || Key == VK_CONTROL) return;

        if(Key != 191 && Key != VK_BACK && Key != VK_DELETE && Key != VK_RETURN) return;

        if(Sel_Start == 0 || RichEdit1->SelStart < Sel_Start || RichEdit1->SelStart > Sel_Start+Sel_Length)
        {
                SelStart = RichEdit1->SelStart;
                ToEnd    = RichEdit1->Text.Length() - SelStart;

                FoundAt1 = RichEdit1->FindText("\n", SelStart, ToEnd, TSearchTypes() >> stMatchCase);

//                if(ToEnd == 0) ToEnd = RichEdit1->SelStart;


                if(FoundAt1 == -1)
                {
                        if(SelStart > 2)
                                FoundAt = RichEdit1->FindText("//", SelStart-2, ToEnd+2, TSearchTypes() >> stMatchCase);
                        else
                                FoundAt = RichEdit1->FindText("//", 0, ToEnd+2, TSearchTypes() >> stMatchCase);
                }
                else
                {
                        if(SelStart > 2)
                                FoundAt = RichEdit1->FindText("//", SelStart-2, FoundAt1-SelStart+1, TSearchTypes() >> stMatchCase);
                        else
                                FoundAt = RichEdit1->FindText("//", 0, FoundAt1-SelStart+1, TSearchTypes() >> stMatchCase);
                }

                if (FoundAt != -1)
                {
                        RichEdit1->SelStart = SelStart;
                        RichEdit1->SelLength = FoundAt-SelStart+1;
                        RichEdit1->SelAttributes->Color = clWindowText;
                        RichEdit1->SelLength = 0;

                        RichEdit1->SelStart = FoundAt;
                        if(FoundAt1 == -1)
                                RichEdit1->SelLength = ToEnd+2;
                        else
                                RichEdit1->SelLength = FoundAt1-FoundAt+1;
                        RichEdit1->SelAttributes->Color = clBlue;
                        RichEdit1->SelLength = 0;
                        RichEdit1->SelStart = SelStart;
                }
                else if(Key == VK_BACK)
                {
                        SelStart = RichEdit1->SelStart;
                        ToEnd    = RichEdit1->Text.Length() - SelStart;

                        if(ToEnd == 0) return;

                        if(SelStart == 0)
                        {
                                if(FoundAt1 == -1)
                                        RichEdit1->SelLength = ToEnd+2;
                                else
                                        RichEdit1->SelLength = FoundAt1-RichEdit1->SelStart+1;

                                RichEdit1->SelAttributes->Color = clWindowText;
                                RichEdit1->SelLength = 0;
                                return;
                        }

                        if(RichEdit1->Text[SelStart] == '/' || RichEdit1->Text[SelStart+1] == '/')
                        {
                                if(FoundAt1 == -1)
                                        RichEdit1->SelLength = ToEnd+2;
                                else
                                        RichEdit1->SelLength = FoundAt1-RichEdit1->SelStart+1;

                                RichEdit1->SelAttributes->Color = clWindowText;
                                RichEdit1->SelLength = 0;
                        }
                }
                else if(Key == VK_DELETE)
                {
                        SelStart = RichEdit1->SelStart;
                        ToEnd    = RichEdit1->Text.Length() - SelStart;

                        if(ToEnd == 0) return;

                        if(RichEdit1->Text[SelStart+1] == '/')
                        {
                                if(FoundAt1 == -1)
                                        RichEdit1->SelLength = ToEnd+2;
                                else
                                        RichEdit1->SelLength = FoundAt1-RichEdit1->SelStart+1;

                                RichEdit1->SelAttributes->Color = clWindowText;
                                RichEdit1->SelLength = 0;
                        }
                }
                else
                {
                        if(FoundAt1 == -1)
                                RichEdit1->SelLength = ToEnd+2;
                        else
                                RichEdit1->SelLength = FoundAt1-RichEdit1->SelStart+1;
                        RichEdit1->SelAttributes->Color = clWindowText;
                        RichEdit1->SelLength = 0;
                }

        }
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image1_ResetPictureClick(TObject *Sender)
{
        char zmin[11], zmax[11];
        char fmin[11], fmax[11];
        char f3min[11], f3max[11];

        if(Panel1->Caption == "FEM")
        {
          sprintf(zmin, "%10.4e", zm_min_disp*1.0e3);
          sprintf(zmax, "%10.4e", zm_max_disp*1.0e3);
          ResetPicture->Edit5->Text = zmin;
          ResetPicture->Edit6->Text = zmax;

          sprintf(fmin, "%10.4e", rm_min_disp*1.0e3);
          sprintf(fmax, "%10.4e", rm_max_disp*1.0e3);
          ResetPicture->Edit1->Text = fmin;
          ResetPicture->Edit2->Text = fmax;

          ResetPicture->Label1->Caption ="Radial coodinates (mm)";
          ResetPicture->Label2->Visible = false;
          ResetPicture->Edit3->Visible = false;
          ResetPicture->Edit4->Visible = false;
        }
        else if(Panel1->Caption == "AXF")
        {
          sprintf(zmin, "%10.4e", z_min_disp*1.0e3);
          sprintf(zmax, "%10.4e", z_max_disp*1.0e3);
          ResetPicture->Edit5->Text = zmin;
          ResetPicture->Edit6->Text = zmax;

          sprintf(fmin, "%10.4e", f_min_disp);
          sprintf(fmax, "%10.4e", f_max_disp);
          ResetPicture->Edit1->Text = fmin;
          ResetPicture->Edit2->Text = fmax;

          if(   Panel3->Caption.Pos(".axd") || Panel3->Caption.Pos(".AXD")
             || Panel3->Caption.Pos(".axf") || Panel3->Caption.Pos(".AXF") )
          {
                ResetPicture->Label1->Caption ="First-order harmonic";
                ResetPicture->Label2->Caption ="Third-order harmonic";

                sprintf(f3min, "%10.4e", f3_min_disp);
                sprintf(f3max, "%10.4e", f3_max_disp);
                ResetPicture->Edit3->Text = f3min;
                ResetPicture->Edit4->Text = f3max;

                ResetPicture->Label2->Visible = true;
                ResetPicture->Edit3->Visible = true;
                ResetPicture->Edit4->Visible = true;
          }
          else
          {
                if(Panel3->Caption.Pos(".axb") || Panel3->Caption.Pos(".AXB"))
                        ResetPicture->Label1->Caption ="Magnetic flux density";

                if(Panel3->Caption.Pos(".axv") || Panel3->Caption.Pos(".AXV"))
                        ResetPicture->Label1->Caption ="Electrostatic scalar potential";

                ResetPicture->Label2->Visible = false;
                ResetPicture->Edit3->Visible = false;
                ResetPicture->Edit4->Visible = false;
          }
        }

        ResetPicture->ShowModal();
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image1_ZoomOutClick(TObject *Sender)
{
  int FS=0;
        Panel1->Width *= 1.0/1.5;
        Panel1->Height *= 1.0/1.5;

        Free_Dynamic_Image1();

        if(Panel1->Caption == "FEM")
        {
                if(mesh.type == "coarse") OpticsAber->CoarseMeshClick(0);

                if(mesh.type == "fine")   OpticsAber->FineMeshClick(0);
        }
        else if(Panel1->Caption == "BIO")
                OpticsAber->MagDCClick(0);
        else if(Panel1->Caption == "CDM")
                OpticsAber->EleDPClick(0);
        else if(Panel1->Caption == "COLUMN")
                OpticsAber->ColumnConfigurationClick(0);
        else if(Panel1->Caption == "AXF")
        {
                int dot_pos;
                String afname;

                Create_Dynamic_Image1();
                if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("V1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axv";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Electrostatic Unit Potential", 1, 1, FS);
                }
                else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("B(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axb";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Magnetic Lens Flux Density", 2, 1, FS);
                }
                else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("D1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axd";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Magnetic Deflection Field", 3, 1, FS);
                }
                else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("F1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axf";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Electrostatic Deflection Field", 4, 1, FS);
                }
        }
        else if(Panel1->Caption == "SPOTS" || Panel1->Caption == "CURRENT")
        {
                Create_Dynamic_Image1();
                IcsForm->Button1Click(0);
        }
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image1_ZoomIn_HClick(TObject *Sender)
{
  int FS=0;
        Zoom1_H *= 1.5;

        Panel1->Width *= Zoom1_H;

        Free_Dynamic_Image1();

        if(Panel1->Caption == "FEM")
        {
                if(mesh.type == "coarse") OpticsAber->CoarseMeshClick(0);

                if(mesh.type == "fine")   OpticsAber->FineMeshClick(0);
        }
        else if(Panel1->Caption == "AXF")
        {
                int dot_pos;
                String afname;

                Create_Dynamic_Image1();
                if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("V1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axv";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Electrostatic Unit Potential", 1, 1, FS);
                }
                else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("B(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axb";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Magnetic Lens Flux Density", 2, 1, FS);
                }
                else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("D1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axd";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Magnetic Deflection Field", 3, 1, FS);
                }
                else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("F1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axf";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Electrostatic Deflection Field", 4, 1, FS);
                }
        }
//        else if(Panel1->Caption == "COLUMN")
//                OpticsAber->ColumnConfigurationClick(0);

        ScrollBox1->HorzScrollBar->Position = Zoom1_Pos_X*Zoom1_H;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image1_ZoomIn_VClick(TObject *Sender)
{
  int FS=0;
        Zoom1_V *= 1.5;
        Panel1->Height *= Zoom1_V;

        Free_Dynamic_Image1();

        if(Panel1->Caption == "FEM")
        {
                if(mesh.type == "coarse") OpticsAber->CoarseMeshClick(0);

                if(mesh.type == "fine")   OpticsAber->FineMeshClick(0);
        }
        else if(Panel1->Caption == "AXF")
        {
                int dot_pos;
                String afname;

                Create_Dynamic_Image1();
                if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("V1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axv";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Electrostatic Unit Potential", 1, 1, FS);
                }
                else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("B(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axb";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Magnetic Lens Flux Density", 2, 1, FS);
                }
                else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("D1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axd";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Magnetic Deflection Field", 3, 1, FS);
                }
                else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("F1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axf";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Electrostatic Deflection Field", 4, 1, FS);
                }
        }
//        else if(Panel1->Caption == "COLUMN")
//                OpticsAber->ColumnConfigurationClick(0);

        ScrollBox1->VertScrollBar->Position = Zoom1_Pos_Y*Zoom1_V;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image1_ZoomIn_HVClick(TObject *Sender)
{
  int FS=0;

        double ratio;

        Zoom1_H = Zoom1_V = 1.5;

        ratio = (double)Panel1_Height0/(double)Panel1_Width0;

        Panel1->Width *= Zoom1_H;
        Panel1->Height = (int)(ratio*Panel1->Width);

        Free_Dynamic_Image1();

        if(Panel1->Caption == "FEM")
        {
                if(mesh.type == "coarse") OpticsAber->CoarseMeshClick(0);

                if(mesh.type == "fine")   OpticsAber->FineMeshClick(0);
        }
        else if(Panel1->Caption == "BIO")
                OpticsAber->MagDCClick(0);
        else if(Panel1->Caption == "CDM")
                OpticsAber->EleDPClick(0);
        else if(Panel1->Caption == "COLUMN")
                OpticsAber->ColumnConfigurationClick(0);
        else if(Panel1->Caption == "AXF")
        {
                int dot_pos;
                String afname;

                Create_Dynamic_Image1();
                if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("V1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axv";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Electrostatic Unit Potential", 1, 1, FS);
                }
                else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("B(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axb";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Magnetic Lens Flux Density", 2, 1, FS);
                }
                else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("D1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axd";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Magnetic Deflection Field", 3, 1, FS);
                }
                else if( (RichEdit1->Lines->Strings[5].UpperCase()).Pos("F1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axf";
                        Plot_Original_Fields(Image1, RichEdit1, afname, "Electrostatic Deflection Field", 4, 1, FS);
                }
        }
        else if(Panel1->Caption == "SPOTS" || Panel1->Caption == "CURRENT")
        {
                Create_Dynamic_Image1();
                IcsForm->Button1Click(0);
        }

        ScrollBox1->HorzScrollBar->Position = Zoom1_Pos_X*Zoom1_H;
        ScrollBox1->VertScrollBar->Position = Zoom1_Pos_Y*Zoom1_V;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image2_ZoomOutClick(TObject *Sender)
{
  int FS=0;

        Panel2->Width *= 1.0/1.5;
        Panel2->Height *= 1.0/1.5;

        Free_Dynamic_Image2();

        if(Panel2->Caption == "AXIAL FIELD")
        {
                int dot_pos, ID;
                String afname, caption;

                Create_Dynamic_Image2();
                if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("V1(") || (RichEdit2->Lines->Strings[5].UpperCase()).Pos("VA("))
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');

                        if(UnitOverall_Form->Overall_RadioButton->Checked)
                        {
                                afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "oxv";
                                caption = "Electrostatic Overall Potential";
                                ID = 10;
                        }
                        else
                        {
                                afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axv";
                                caption = "Electrostatic Uint Potential";
                                ID = 1;
                        }
                        Plot_Original_Fields(Image2, RichEdit2, afname, caption, ID, 1, FS);
                }
                else if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("B(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axb";
                        Plot_Original_Fields(Image2, RichEdit2, afname, "Magnetic Lens Flux Density", 2, 1, FS);
                }
                else if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("D1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axd";
                        Plot_Original_Fields(Image2, RichEdit2, afname, "Magnetic Deflection Field", 3, 1, FS);
                }
                else if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("F1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axf";
                        Plot_Original_Fields(Image2, RichEdit2, afname, "Electrostatic Deflection Field", 4, 1, FS);
                }
        }
        else if(Panel2->Caption == "EQUI POT")
        {
                Create_Dynamic_Image2();
                Plot_EquiPot_Lines(Image2, 1, FS);
        }
        else if(Panel2->Caption == "EL_FIELD")
                OpticsAber->ELensFieldClick(0);
        else if(Panel2->Caption == "ML_FIELD")
                OpticsAber->MLensFieldClick(0);
        else if(Panel2->Caption == "MD_FIELD")
                OpticsAber->MainDefFieldClick(0);
        else if(Panel2->Caption == "SD_FIELD")
                OpticsAber->SubDefFieldClick(0);
        else if(Panel2->Caption == "TD_FIELD")
                OpticsAber->TertDefFieldClick(0);
        else if(Panel2->Caption == "FOCUS_RAY")
                OpticsAber->FocusRaysClick(0);
        else if(Panel2->Caption == "MD_RAY")
                OpticsAber->MainDefRayClick(0);
        else if(Panel2->Caption == "SD_RAY")
                OpticsAber->SubDefRayClick(0);
        else if(Panel2->Caption == "TD_RAY")
                OpticsAber->TertDefRayClick(0);
        else if(Panel2->Caption == "SPOTS" || Panel2->Caption == "CURRENT")
        {
                Create_Dynamic_Image2();
                IcsForm->Button1Click(0);
        }
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image2_ZoomIn_HClick(TObject *Sender)
{
  int FS=0;

        Zoom2_H *= 1.5;

        Panel2->Width *= Zoom2_H;

        Free_Dynamic_Image2();

        if(Panel2->Caption == "AXIAL FIELD")
        {
                int dot_pos, ID;
                String afname, caption;

                Create_Dynamic_Image2();
                if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("V1(") || (RichEdit2->Lines->Strings[5].UpperCase()).Pos("VA("))
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');

                        if(UnitOverall_Form->Overall_RadioButton->Checked)
                        {
                                afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "oxv";
                                caption = "Electrostatic Overall Potential";
                                ID = 10;
                        }
                        else
                        {
                                afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axv";
                                caption = "Electrostatic Uint Potential";
                                ID = 1;
                        }
                        Plot_Original_Fields(Image2, RichEdit2, afname, caption, ID, 1, FS);
                }
                else if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("B(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axb";
                        Plot_Original_Fields(Image2, RichEdit2, afname, "Magnetic Lens Flux Density", 2, 1, FS);
                }
                else if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("D1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axd";
                        Plot_Original_Fields(Image2, RichEdit2, afname, "Magnetic Deflection Field", 3, 1, FS);
                }
                else if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("F1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axf";
                        Plot_Original_Fields(Image2, RichEdit2, afname, "Electrostatic Deflection Field", 4, 1, FS);
                }
        }
        else if(Panel2->Caption == "EQUI POT")
        {
                Create_Dynamic_Image2();
                Plot_EquiPot_Lines(Image2, 1, FS);
        }

        ScrollBox2->HorzScrollBar->Position = Zoom2_Pos_X*Zoom2_H;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image2_ZoomIn_VClick(TObject *Sender)
{
  int FS=0;

        Zoom2_V *= 1.5;
        Panel2->Height *= Zoom2_V;

        Free_Dynamic_Image2();

        if(Panel2->Caption == "AXIAL FIELD")
        {
                int dot_pos, ID;
                String afname, caption;

                Create_Dynamic_Image2();
                if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("V1(") || (RichEdit2->Lines->Strings[5].UpperCase()).Pos("VA("))
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');

                        if(UnitOverall_Form->Overall_RadioButton->Checked)
                        {
                                afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "oxv";
                                caption = "Electrostatic Overall Potential";
                                ID = 10;
                        }
                        else
                        {
                                afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axv";
                                caption = "Electrostatic Uint Potential";
                                ID = 1;
                        }
                        Plot_Original_Fields(Image2, RichEdit2, afname, caption, ID, 1, FS);
                }
                else if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("B(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axb";
                        Plot_Original_Fields(Image2, RichEdit2, afname, "Magnetic Lens Flux Density", 2, 1, FS);
                }
                else if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("D1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axd";
                        Plot_Original_Fields(Image2, RichEdit2, afname, "Magnetic Deflection Field", 3, 1, FS);
                }
                else if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("F1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axf";
                        Plot_Original_Fields(Image2, RichEdit2, afname, "Electrostatic Deflection Field", 4, 1, FS);
                }
        }
        else if(Panel2->Caption == "EQUI POT")
        {
                Create_Dynamic_Image2();
                Plot_EquiPot_Lines(Image2, 1, FS);
        }

        ScrollBox2->VertScrollBar->Position = Zoom2_Pos_Y*Zoom2_V;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image2_ZoomIn_HVClick(TObject *Sender)
{
  int FS=0;

        double ratio;
        int ID;
        String caption, afname;

        Zoom2_H = Zoom2_V = 1.5;

        ratio = (double)Panel2_Height0/(double)Panel2_Width0;

        Panel2->Width *= Zoom2_H;
        Panel2->Height = (int)(ratio*Panel2->Width);

        Free_Dynamic_Image2();

        if(Panel2->Caption == "AXIAL FIELD")
        {
                int dot_pos;
                String afname;

                Create_Dynamic_Image2();
                if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("V1(") || (RichEdit2->Lines->Strings[5].UpperCase()).Pos("VA("))
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');

                        if(UnitOverall_Form->Overall_RadioButton->Checked)
                        {
                                afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "oxv";
                                caption = "Electrostatic Overall Potential";
                                ID = 10;
                        }
                        else
                        {
                                afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axv";
                                caption = "Electrostatic Uint Potential";
                                ID = 1;
                        }
                        Plot_Original_Fields(Image2, RichEdit2, afname, caption, ID, 1, FS);
                }
                else if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("B(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axb";
                        Plot_Original_Fields(Image2, RichEdit2, afname, "Magnetic Lens Flux Density", 2, 1, FS);
                }
                else if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("D1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axd";
                        Plot_Original_Fields(Image2, RichEdit2, afname, "Magnetic Deflection Field", 3, 1, FS);
                }
                else if( (RichEdit2->Lines->Strings[5].UpperCase()).Pos("F1(") )
                {
                        dot_pos  = OpticsAber->InputFileName.Pos('.');
                        afname   = OpticsAber->InputFileName.Delete(dot_pos+1, 3) + "axf";
                        Plot_Original_Fields(Image2, RichEdit2, afname, "Electrostatic Deflection Field", 4, 1, FS);
                }
        }
        else if(Panel2->Caption == "EQUI POT")
        {
                Create_Dynamic_Image2();
                Plot_EquiPot_Lines(Image2, 1, FS);
        }
        else if(Panel2->Caption == "EL_FIELD")
                OpticsAber->ELensFieldClick(0);
        else if(Panel2->Caption == "ML_FIELD")
                OpticsAber->MLensFieldClick(0);
        else if(Panel2->Caption == "MD_FIELD")
                OpticsAber->MainDefFieldClick(0);
        else if(Panel2->Caption == "SD_FIELD")
                OpticsAber->SubDefFieldClick(0);
        else if(Panel2->Caption == "TD_FIELD")
                OpticsAber->TertDefFieldClick(0);
        else if(Panel2->Caption == "FOCUS_RAY")
                OpticsAber->FocusRaysClick(0);
        else if(Panel2->Caption == "MD_RAY")
                OpticsAber->MainDefRayClick(0);
        else if(Panel2->Caption == "SD_RAY")
                OpticsAber->SubDefRayClick(0);
        else if(Panel2->Caption == "TD_RAY")
                OpticsAber->TertDefRayClick(0);
        else if(Panel2->Caption == "SPOTS" || Panel2->Caption == "CURRENT")
        {
                Create_Dynamic_Image2();
                IcsForm->Button1Click(0);
        }



        ScrollBox2->HorzScrollBar->Position = Zoom2_Pos_X*Zoom2_H;
        ScrollBox2->VertScrollBar->Position = Zoom2_Pos_Y*Zoom2_V;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Create_Dynamic_Image1()
{
        if(Image1 == 0)
        {
                Image1 = new TImage(Panel1);
                Image1->Parent = Panel1;
                Image1->Align = alClient;
                Image1->AutoSize = false;
                Image1->Width = Panel1->Width-2;
                Image1->Height = Panel1->Height-2;
                Image1->PopupMenu = Image1_PopupMenu;

                Image1->OnMouseMove = Image1MouseMove;
                Image1->OnMouseDown = Image1MouseDown;
        }
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Free_Dynamic_Image1()
{
        delete Image1;
        Image1 = 0;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image1MouseMove(TObject *Sender,
      TShiftState Shift, int X, int Y)
{
        RichEdit1_FullScreen->Enabled = false;
        RichEdit2_FullScreen->Enabled = false;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image1MouseDown(TObject *Sender,
      TMouseButton Button, TShiftState Shift, int X, int Y)
{
//        if(   Panel3->Caption.Pos(".axb") || Panel3->Caption.Pos(".AXB")
//           || Panel3->Caption.Pos(".axd") || Panel3->Caption.Pos(".AXD")
//           || Panel3->Caption.Pos(".axf") || Panel3->Caption.Pos(".AXF") )

        ScrollBox1->SetFocus();

        Zoom1_Pos_X = X;
        Zoom1_Pos_Y = Y;
        if(   Panel1->Caption == "FEM" || Panel1->Caption == "AXF")
        {
                Image1_ResetPicture->Visible = true;
                Image1_ZoomIn_H->Enabled = true;
                Image1_ZoomIn_V->Enabled = true;
        }
        else
        {
                Image1_ResetPicture->Visible = false;
                Image1_ZoomIn_H->Enabled = false;
                Image1_ZoomIn_V->Enabled = false;
        }

        if(Panel1->Caption == "SPOTS")
                Image1_ViewSpoFile->Visible = true;
        else
                Image1_ViewSpoFile->Visible = false;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Create_Dynamic_Image2()
{
        if(Image2 == 0)
        {
                Image2 = new TImage(Panel2);
                Image2->Parent = Panel2;
                Image2->Align = alClient;
                Image2->AutoSize = false;
                Image2->Width = Panel2->Width-2;
                Image2->Height = Panel2->Height-2;
                Image2->PopupMenu = Image2_PopupMenu;

                Image2->OnMouseMove = Image2MouseMove;
                Image2->OnMouseDown = Image2MouseDown;
        }
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Free_Dynamic_Image2()
{
        delete Image2;
        Image2 = 0;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image2MouseMove(TObject *Sender,
      TShiftState Shift, int X, int Y)
{
        RichEdit1_FullScreen->Enabled = false;
        RichEdit2_FullScreen->Enabled = false;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image2MouseDown(TObject *Sender,
      TMouseButton Button, TShiftState Shift, int X, int Y)
{
//        if(   Panel4->Caption.Pos(".axb") || Panel4->Caption.Pos(".AXB")
//           || Panel4->Caption.Pos(".axd") || Panel4->Caption.Pos(".AXD")
//           || Panel4->Caption.Pos(".axf") || Panel4->Caption.Pos(".AXF") )


        ScrollBox2->SetFocus();

        Zoom2_Pos_X = X;
        Zoom2_Pos_Y = Y;


        if(   Panel2->Caption == "AXIAL FIELD" || Panel2->Caption == "EQUI POT")
        {
                Image2_ZoomIn_H->Enabled = true;
                Image2_ZoomIn_V->Enabled = true;
        }
        else
        {
                Image2_ZoomIn_H->Enabled = false;
                Image2_ZoomIn_V->Enabled = false;
        }


        if(   Panel2->Caption == "AXIAL FIELD")
                Image2_ResetPicture->Visible = true;
        else
                Image2_ResetPicture->Visible = false;

        if(Panel2->Caption == "SPOTS")
                Image2_ViewSpoFile->Visible = true;
        else
                Image2_ViewSpoFile->Visible = false;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image1_HomeViewClick(TObject *Sender)
{
  int FS = 0;
      String afname, ext, caption;
      int dot_pos, ID;
      char zmin[11], zmax[11];
      char fmin[11], fmax[11];
      char f3min[11], f3max[11];

      Zoom1_H = Zoom1_V = 1.0;

      Panel1->Width = Panel1_Width0;
      Panel1->Height = Panel1_Height0;

      Image1->Width = Panel1_Width0-2;
      Image1->Height = Panel1_Height0-2;


      if(Panel1->Caption == "FEM")
      {
        Reset_Mesh_Picture = 0;

        if(mesh.type == "coarse")
                OpticsAber->CoarseMeshClick(0);
        else if(mesh.type == "fine")
                OpticsAber->FineMeshClick(0);
      }
      else if(Panel1->Caption == "BIO")
                OpticsAber->MagDCClick(0);
      else if(Panel1->Caption == "CDM")
                OpticsAber->EleDPClick(0);
      else if(Panel1->Caption == "COLUMN")
                OpticsAber->ColumnConfigurationClick(0);
      else if(Panel1->Caption == "AXF")
      {
       Reset_axf_Picture = 0;

       if(OpticsAber->ELens->Enabled == true || Panel3->Caption.Pos(".axv") || Panel3->Caption.Pos(".AXV"))
       {
        ext = "axv";
        caption = "Electrostatic Unit Potential";
        ID = 1;
       }
       else if(OpticsAber->MLens->Enabled == true || Panel3->Caption.Pos(".axb") || Panel3->Caption.Pos(".AXB"))
       {
        ext = "axb";
        caption = "Magnetic Lens Flux Density";
        ID = 2;
       }
       else if(OpticsAber->MDef->Enabled == true || Panel3->Caption.Pos(".axd") || Panel3->Caption.Pos(".AXD"))
       {
        ext = "axd";
        caption = "Magnetic Deflection Field";
        ID = 3;
       }
       else if(OpticsAber->EDef->Enabled == true || Panel3->Caption.Pos(".axf") || Panel3->Caption.Pos(".AXF"))
       {
        ext = "axf";
        caption = "Electrostatic Deflection Field";
        ID = 4;
       }

       dot_pos  = Panel3->Caption.Pos('.');
       afname   = Panel3->Caption.Delete(dot_pos+1, 3) + ext;

       Plot_Original_Fields(Image1, RichEdit1, afname, caption, ID, 1, FS);
     }
     else if(Panel1->Caption == "SPOTS" || Panel1->Caption == "CURRENT")
     {
                Create_Dynamic_Image1();
                IcsForm->Button1Click(0);
     }
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::Image2_HomwViewClick(TObject *Sender)
{
  int FS=0;

      String afname, ext, caption;
      int dot_pos, ID;
      char zmin[11], zmax[11];
      char fmin[11], fmax[11];
      char f3min[11], f3max[11];

      Zoom2_H = Zoom2_V = 1.0;

      Panel2->Width = Panel2_Width0;
      Panel2->Height = Panel2_Height0;

      Image2->Width = Panel2_Width0-2;
      Image2->Height = Panel2_Height0-2;


      if(Panel2->Caption == "AXIAL FIELD")
      {
       Reset_axf_Picture = 0;

       if(OpticsAber->ELens->Enabled == true || Panel4->Caption.Pos(".axv") || Panel4->Caption.Pos(".AXV") || Panel4->Caption.Pos(".oxv") || Panel4->Caption.Pos(".OXV"))
       {
        if(UnitOverall_Form->Overall_RadioButton->Checked)
        {
         ext = "oxv";
         caption = "Electrostatic Overall Potential";
         ID = 10;
        }
        else
        {
         ext = "axv";
         caption = "Electrostatic Unit Potential";
         ID = 1;
        }
       }
       else if(OpticsAber->MLens->Enabled == true || Panel4->Caption.Pos(".axb") || Panel4->Caption.Pos(".AXB"))
       {
        ext = "axb";
        caption = "Magnetic Lens Flux Density";
        ID = 2;
       }
       else if(OpticsAber->MDef->Enabled == true || Panel4->Caption.Pos(".axd") || Panel4->Caption.Pos(".AXD"))
       {
        ext = "axd";
        caption = "Magnetic Deflection Field";
        ID = 3;
       }
       else if(OpticsAber->EDef->Enabled == true || Panel4->Caption.Pos(".axf") || Panel4->Caption.Pos(".AXF"))
       {
        ext = "axf";
        caption = "Electrostatic Deflection Field";
        ID = 4;
       }

       dot_pos  = Panel3->Caption.Pos('.');
       afname   = Panel3->Caption.Delete(dot_pos+1, 3) + ext;

       Plot_Original_Fields(Image2, RichEdit2, afname, caption, ID, 1, FS);
     }
     else if(Panel2->Caption == "EQUI POT")
     {
                Create_Dynamic_Image2();
                Plot_EquiPot_Lines(Image2, 1, FS);
     }
     else if(Panel2->Caption == "EL_FIELD")
                OpticsAber->ELensFieldClick(0);
     else if(Panel2->Caption == "ML_FIELD")
                OpticsAber->MLensFieldClick(0);
     else if(Panel2->Caption == "MD_FIELD")
                OpticsAber->MainDefFieldClick(0);
     else if(Panel2->Caption == "SD_FIELD")
                OpticsAber->SubDefFieldClick(0);
     else if(Panel2->Caption == "TD_FIELD")
                OpticsAber->TertDefFieldClick(0);
     else if(Panel2->Caption == "FOCUS_RAY")
                OpticsAber->FocusRaysClick(0);
     else if(Panel2->Caption == "MD_RAY")
                OpticsAber->MainDefRayClick(0);
     else if(Panel2->Caption == "SD_RAY")
                OpticsAber->SubDefRayClick(0);
     else if(Panel2->Caption == "TD_RAY")
                OpticsAber->TertDefRayClick(0);
     else if(Panel2->Caption == "TD_RAY")
                OpticsAber->TertDefRayClick(0);
     else if(Panel2->Caption == "SPOTS" || Panel2->Caption == "CURRENT")
     {
                Create_Dynamic_Image2();
                IcsForm->Button1Click(0);
     }


//     else if(Panel1->Caption == "SPOTS" || Panel1->Caption == "CURRENT")
//     {
//                Create_Dynamic_Image1();
//                IcsForm->Button1Click(0);
//     }
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::ScrollBox1MouseWheelDown(TObject *Sender,
      TShiftState Shift, TPoint &MousePos, bool &Handled)
{
        ScrollBox1->VertScrollBar->Position += 5;
}
//---------------------------------------------------------------------------

void __fastcall TMDIChild::ScrollBox1MouseWheelUp(TObject *Sender,
      TShiftState Shift, TPoint &MousePos, bool &Handled)
{
        ScrollBox1->VertScrollBar->Position -= 5;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::ScrollBox2MouseWheelDown(TObject *Sender,
      TShiftState Shift, TPoint &MousePos, bool &Handled)
{
        ScrollBox2->VertScrollBar->Position += 5;
}
//---------------------------------------------------------------------------
void __fastcall TMDIChild::ScrollBox2MouseWheelUp(TObject *Sender,
      TShiftState Shift, TPoint &MousePos, bool &Handled)
{
        ScrollBox2->VertScrollBar->Position -= 5;
}
//---------------------------------------------------------------------------

