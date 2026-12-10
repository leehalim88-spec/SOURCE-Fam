//---------------------------------------------------------------------------

#include <vcl.h>
#pragma hdrstop

#include "AberMain.h"
#include "AberIO.h"
#include "AberGRA.h"
#include "ChildWin.h"
#
#include "ResetPic.h"
//---------------------------------------------------------------------------
#pragma package(smart_init)
#pragma resource "*.dfm"
TResetPicture *ResetPicture;
//---------------------------------------------------------------------------
__fastcall TResetPicture::TResetPicture(TComponent* Owner)
        : TForm(Owner)
{
}
//---------------------------------------------------------------------------
void __fastcall TResetPicture::Button1Click(TObject *Sender)
{
    String afname, ext, caption;
    int dot_pos, ID;
    int FS;

    try
    {
      if(Label1->Caption.Pos("Radial"))
      {
       if(Check_Valid_Data (Edit5->Text))
          InputData[AI]->zm_min = Edit5->Text.ToDouble()*1.0e-3;
       else
       {
          Edit5->Font->Color = clRed;
          throw Exception(": Invalid value for minimum value of axial coordinates");
       }

       if(Check_Valid_Data (Edit6->Text))
          InputData[AI]->zm_max = Edit6->Text.ToDouble()*1.0e-3;
       else
       {
          Edit6->Font->Color = clRed;
          throw Exception(": Invalid value for maximum value of axial coordinates");
       }

       if(Check_Valid_Data (Edit1->Text))
        InputData[AI]->rm_min = Edit1->Text.ToDouble()*1.0e-3;
       else
        {
          Edit1->Font->Color = clRed;
          throw Exception(": Invalid value for minimum value of radial coordinates");
        }

       if(Check_Valid_Data (Edit2->Text))
        InputData[AI]->rm_max = Edit2->Text.ToDouble()*1.0e-3;
       else
        {
          Edit2->Font->Color = clRed;
          throw Exception(": Invalid value for maximum value of radial coordinates");
        }

       InputData[AI]->Reset_Mesh_Picture = 1;
      }
      else
      {
       if(Check_Valid_Data (Edit1->Text))
        InputData[AI]->f_min = Edit1->Text.ToDouble();
       else
        {
          Edit1->Font->Color = clRed;
          throw Exception(": Invalid value for minimum value of function");
        }

       if(Check_Valid_Data (Edit2->Text))
        InputData[AI]->f_max = Edit2->Text.ToDouble();
       else
        {
          Edit2->Font->Color = clRed;
          throw Exception(": Invalid value for maximum value of function");
        }

       if(Edit3->Visible)
       {
        if(Check_Valid_Data (Edit3->Text))
          InputData[AI]->f3_min = Edit3->Text.ToDouble();
        else
        {
          Edit3->Font->Color = clRed;
          throw Exception(": Invalid value for minimum value of function");
        }
       }

       if(Edit4->Visible)
       {
        if(Check_Valid_Data (Edit4->Text))
          InputData[AI]->f3_max = Edit4->Text.ToDouble();
        else
        {
          Edit4->Font->Color = clRed;
          throw Exception(": Invalid value for maximum value of function");
        }
       }

       if(Check_Valid_Data (Edit5->Text))
          InputData[AI]->z_min = Edit5->Text.ToDouble()*1.0e-3;
       else
       {
          Edit5->Font->Color = clRed;
          throw Exception(": Invalid value for minimum value of axial coordinates");
       }

       if(Check_Valid_Data (Edit6->Text))
          InputData[AI]->z_max = Edit6->Text.ToDouble()*1.0e-3;
       else
       {
          Edit6->Font->Color = clRed;
          throw Exception(": Invalid value for maximum value of axial coordinates");
       }

       InputData[AI]->Reset_axf_Picture = 1;
      }



      if(Label1->Caption.Pos("Radial"))
      {
        if(InputData[AI]->mesh.type == "coarse")
                OpticsAber->CoarseMeshClick(0);
        else if(InputData[AI]->mesh.type == "fine")
                OpticsAber->FineMeshClick(0);
      }
      else if(InputData[AI]->Panel1->Caption == "AXF" || InputData[AI]->Panel2->Caption == "AXIAL FIELD")
      {
       if(OpticsAber->ELens->Enabled == true)
       {
         if(  InputData[AI]->Panel3->Caption.Pos(".axv") || InputData[AI]->Panel3->Caption.Pos(".AXV")
           || InputData[AI]->Panel4->Caption.Pos(".axv") || InputData[AI]->Panel4->Caption.Pos(".AXV"))
         {
          ext = "axv";
          ID = 1;
          caption = "Electrostatic Unit Potential";
         }
         else if(InputData[AI]->Panel4->Caption.Pos(".oxv") || InputData[AI]->Panel4->Caption.Pos(".OXV"))
         {
          ext = "oxv";
          ID = 10;
          caption = "Electrostatic Overall Potential";
         }
       }
       else if(OpticsAber->MLens->Enabled == true || InputData[AI]->Panel3->Caption.Pos(".axb") || InputData[AI]->Panel3->Caption.Pos(".AXB"))
       {
        ext = "axb";
        caption = "Magnetic Lens Flux Density";
        ID = 2;
       }
       else if(OpticsAber->MDef->Enabled == true || InputData[AI]->Panel3->Caption.Pos(".axd") || InputData[AI]->Panel3->Caption.Pos(".AXD"))
       {
        ext = "axd";
        caption = "Magnetic Deflection Field";
        ID = 3;
       }
       else if(OpticsAber->EDef->Enabled == true || InputData[AI]->Panel3->Caption.Pos(".axf") || InputData[AI]->Panel3->Caption.Pos(".AXF"))
       {
        ext = "axf";
        caption = "Electrostatic Deflection Field";
        ID = 4;
       }

       dot_pos  = InputData[AI]->Panel3->Caption.Pos('.');
       afname   = InputData[AI]->Panel3->Caption.Delete(dot_pos+1, 3) + ext;

       if(InputData[AI]->Panel3->Caption.Pos(".ax") || InputData[AI]->Panel3->Caption.Pos(".AX"))
       {
                Plot_Original_Fields(InputData[AI]->Image1, InputData[AI]->RichEdit1, afname, caption, ID, 1, FS);
       }
       else
       {
                Plot_Original_Fields(InputData[AI]->Image2, InputData[AI]->RichEdit2, afname, caption, ID, 1, FS);
       }
     }
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TResetPicture::Button2Click(TObject *Sender)
{
        Close();
}
//---------------------------------------------------------------------------
void __fastcall TResetPicture::Edit1KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit1->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TResetPicture::Edit2KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit2->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TResetPicture::Edit3KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit3->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TResetPicture::Edit4KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit4->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TResetPicture::FormActivate(TObject *Sender)
{
        Width = (int)(403.0*ratio_w);
        Height = (int)(197*ratio_h);

        Label1->Top        = (int)(ratio_h * 60);
        Label1->Left       = (int)(ratio_w * 13);
        Label1->Font->Size = (int)(ratio_w * 8);

        Label2->Top        = (int)(ratio_h * 82);
        Label2->Left       = (int)(ratio_w * 13);
        Label2->Font->Size = (int)(ratio_w * 8);

        Label3->Top        = (int)(ratio_h * 12);
        Label3->Left       = (int)(ratio_w * 199);
        Label3->Font->Size = (int)(ratio_w * 8);

        Label4->Top        = (int)(ratio_h * 12);
        Label4->Left       = (int)(ratio_w * 293);
        Label4->Font->Size = (int)(ratio_w * 8);

        Label5->Top        = (int)(ratio_h * 38);
        Label5->Left       = (int)(ratio_w * 13);
        Label5->Font->Size = (int)(ratio_w * 8);

        Edit1->Top        = (int)(ratio_h * 58);
        Edit1->Left       = (int)(ratio_w * 178);
        Edit1->Height     = (int)(ratio_h * 21);
        Edit1->Width      = (int)(ratio_w * 100);
        Edit1->Font->Size  = (int)(ratio_w * 8);

        Edit2->Top        = (int)(ratio_h * 58);
        Edit2->Left       = (int)(ratio_w * 276);
        Edit2->Height     = (int)(ratio_h * 21);
        Edit2->Width      = (int)(ratio_w * 100);
        Edit2->Font->Size  = (int)(ratio_w * 8);

        Edit3->Top        = (int)(ratio_h * 79);
        Edit3->Left       = (int)(ratio_w * 178);
        Edit3->Height     = (int)(ratio_h * 21);
        Edit3->Width      = (int)(ratio_w * 100);
        Edit3->Font->Size  = (int)(ratio_w * 8);

        Edit4->Top        = (int)(ratio_h * 79);
        Edit4->Left       = (int)(ratio_w * 276);
        Edit4->Height     = (int)(ratio_h * 21);
        Edit4->Width      = (int)(ratio_w * 100);
        Edit4->Font->Size  = (int)(ratio_w * 8);

        Edit5->Top        = (int)(ratio_h * 36);
        Edit5->Left       = (int)(ratio_w * 178);
        Edit5->Height     = (int)(ratio_h * 21);
        Edit5->Width      = (int)(ratio_w * 100);
        Edit5->Font->Size  = (int)(ratio_w * 8);

        Edit6->Top        = (int)(ratio_h * 36);
        Edit6->Left       = (int)(ratio_w * 276);
        Edit6->Height     = (int)(ratio_h * 21);
        Edit6->Width      = (int)(ratio_w * 100);
        Edit6->Font->Size  = (int)(ratio_w * 8);

        Button1->Top        = (int)(ratio_h * 127);
        Button1->Left       = (int)(ratio_w * 177);
        Button1->Height     = (int)(ratio_h * 25);
        Button1->Width      = (int)(ratio_w * 75);
        Button1->Font->Size  = (int)(ratio_w * 8);

        Button2->Top        = (int)(ratio_h * 127);
        Button2->Left       = (int)(ratio_w * 301);
        Button2->Height     = (int)(ratio_h * 25);
        Button2->Width      = (int)(ratio_w * 75);
        Button2->Font->Size  = (int)(ratio_w * 8);

        Button3->Top        = (int)(ratio_h * 127);
        Button3->Left       = (int)(ratio_w * 15);
        Button3->Height     = (int)(ratio_h * 25);
        Button3->Width      = (int)(ratio_w * 75);
        Button3->Font->Size  = (int)(ratio_w * 8);
}
//---------------------------------------------------------------------------
void __fastcall TResetPicture::Button3Click(TObject *Sender)
{
      String afname, ext, caption;
      int dot_pos, ID;
      int FS=0;
      char zmin[11], zmax[11];
      char fmin[11], fmax[11];
      char f3min[11], f3max[11];


      InputData[AI]->Zoom1_H = InputData[AI]->Zoom1_V = 1.0;

      InputData[AI]->Panel1->Width = InputData[AI]->Panel1_Width0;
      InputData[AI]->Panel1->Height = InputData[AI]->Panel1_Height0;

      InputData[AI]->Image1->Width = InputData[AI]->Panel1_Width0-2;
      InputData[AI]->Image1->Height = InputData[AI]->Panel1_Height0-2;


      if(Label1->Caption.Pos("Radial"))
      {
        InputData[AI]->Reset_Mesh_Picture = 0;

        if(InputData[AI]->mesh.type == "coarse")
                OpticsAber->CoarseMeshClick(0);
        else if(InputData[AI]->mesh.type == "fine")
                OpticsAber->FineMeshClick(0);

        sprintf(zmin, "%10.4e", InputData[AI]->zm_min_disp*1.0e3);
        sprintf(zmax, "%10.4e", InputData[AI]->zm_max_disp*1.0e3);
        ResetPicture->Edit5->Text = zmin;
        ResetPicture->Edit6->Text = zmax;

        sprintf(fmin, "%10.4e", InputData[AI]->rm_min_disp*1.0e3);
        sprintf(fmax, "%10.4e", InputData[AI]->rm_max_disp*1.0e3);
        ResetPicture->Edit1->Text = fmin;
        ResetPicture->Edit2->Text = fmax;
      }
      else if(InputData[AI]->Panel1->Caption == "AXF" || InputData[AI]->Panel2->Caption == "AXIAL FIELD")
      {
       InputData[AI]->Reset_axf_Picture = 0;

       if(OpticsAber->ELens->Enabled == true || InputData[AI]->Panel3->Caption.Pos(".axv") || InputData[AI]->Panel3->Caption.Pos(".AXV"))
       {
        ext = "axv";
        caption = "Electrostatic Unit Potential";
        ID = 1;
       }
       else if(OpticsAber->MLens->Enabled == true || InputData[AI]->Panel3->Caption.Pos(".axb") || InputData[AI]->Panel3->Caption.Pos(".AXB"))
       {
        ext = "axb";
        caption = "Magnetic Lens Flux Density";
        ID = 2;
       }
       else if(OpticsAber->MDef->Enabled == true || InputData[AI]->Panel3->Caption.Pos(".axd") || InputData[AI]->Panel3->Caption.Pos(".AXD"))
       {
        ext = "axd";
        caption = "Magnetic Deflection Field";
        ID = 3;
       }
       else if(OpticsAber->EDef->Enabled == true || InputData[AI]->Panel3->Caption.Pos(".axf") || InputData[AI]->Panel3->Caption.Pos(".AXF"))
       {
        ext = "axf";
        caption = "Electrostatic Deflection Field";
        ID = 4;
       }

       dot_pos  = InputData[AI]->Panel3->Caption.Pos('.');
       afname   = InputData[AI]->Panel3->Caption.Delete(dot_pos+1, 3) + ext;

       if(InputData[AI]->Panel3->Caption.Pos(".ax") || InputData[AI]->Panel3->Caption.Pos(".AX"))
       {
                Plot_Original_Fields(InputData[AI]->Image1, InputData[AI]->RichEdit1, afname, caption, ID, 1, FS);
       }
       else
       {
                Plot_Original_Fields(InputData[AI]->Image2, InputData[AI]->RichEdit2, afname, caption, ID, 1, FS);
       }

       sprintf(zmin, "%10.4e", InputData[AI]->z_min_disp*1.0e3);
       sprintf(zmax, "%10.4e", InputData[AI]->z_max_disp*1.0e3);
       ResetPicture->Edit5->Text = zmin;
       ResetPicture->Edit6->Text = zmax;

       sprintf(fmin, "%10.4e", InputData[AI]->f_min_disp);
       sprintf(fmax, "%10.4e", InputData[AI]->f_max_disp);
       ResetPicture->Edit1->Text = fmin;
       ResetPicture->Edit2->Text = fmax;

       sprintf(f3min, "%10.4e", InputData[AI]->f3_min_disp);
       sprintf(f3max, "%10.4e", InputData[AI]->f3_max_disp);
       ResetPicture->Edit3->Text = f3min;
       ResetPicture->Edit4->Text = f3max;
     }
}
//---------------------------------------------------------------------------

