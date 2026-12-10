//---------------------------------------------------------------------------

#include <vcl.h>
#pragma hdrstop

#include "AberMain.h"
#include "AberIO.h"
#include "AberGRA.h"
#include "ChildWin.h"
#include "PlotIcs.h"
#include "GUIPlot.h"
//---------------------------------------------------------------------------
#pragma package(smart_init)
#pragma resource "*.dfm"
TIcsForm *IcsForm;

const Complex WI = Complex (0.0, 1.0);
const Complex W0 = Complex (0.0, 0.0);

//---------------------------------------------------------------------------
__fastcall TIcsForm::TIcsForm(TComponent* Owner)
        : TForm(Owner)
{
    num_sb = num_spot = num_dot = 0;
    ap = NULL;
    xdef = ydef = NULL;
    si = wbi = spot = NULL;

    active_count = 0;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Initialize_IcsData()
{
    InputData[AI]->IcsData.alpha = InputData[AI]->focus.alpha;
    InputData[AI]->IcsData.xb    = InputData[AI]->focus.fb;
    InputData[AI]->IcsData.yb    = InputData[AI]->focus.fb;
    InputData[AI]->IcsData.xm    = InputData[AI]->focus.fm;
    InputData[AI]->IcsData.ym    = InputData[AI]->focus.fm;
    InputData[AI]->IcsData.xs    = InputData[AI]->focus.fs;
    InputData[AI]->IcsData.ys    = InputData[AI]->focus.fs;
    InputData[AI]->IcsData.xt    = InputData[AI]->focus.ft;
    InputData[AI]->IcsData.yt    = InputData[AI]->focus.ft;
    InputData[AI]->IcsData.dvv0  = InputData[AI]->focus.dv;
    InputData[AI]->IcsData.dvv   = InputData[AI]->focus.dv;
    InputData[AI]->IcsData.vi    = InputData[AI]->focus.vi;
    InputData[AI]->IcsData.dvv_step = 0.0;

    InputData[AI]->IcsData.scale = 0.0;
    InputData[AI]->IcsData.nsb   = 3;
    InputData[AI]->IcsData.ngrid = 3;
    InputData[AI]->IcsData.nring = 10;
    InputData[AI]->IcsData.ndot  = 6;
    InputData[AI]->IcsData.nchro = 3;

    InputData[AI]->IcsData.nseed = 10;
    InputData[AI]->IcsData.kray = 250000;
    InputData[AI]->IcsData.kbin = 25;

    InputData[AI]->IcsData.PlotEffect= "Spot";
    InputData[AI]->IcsData.PlotType = "Axial";
    InputData[AI]->IcsData.BeamShape= "Square";
    InputData[AI]->IcsData.AutoScale= "On";
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Set_PlotIcs_Table()
{
    Initialize_IcsData();

    main_field = (InputData[AI]->IcsData.xm + InputData[AI]->IcsData.ym > 0.0) ? 1 : 0;
    sub_field  = (InputData[AI]->IcsData.xs + InputData[AI]->IcsData.ys > 0.0) ? 1 : 0;
    tert_field = (InputData[AI]->IcsData.xt + InputData[AI]->IcsData.yt > 0.0) ? 1 : 0;
    shaped_beam= (InputData[AI]->IcsData.xb + InputData[AI]->IcsData.yb > 0.0) ? 1 : 0;

// HL 4/3/05

  if(InputData[AI]->ComboBox1_Text == "")
  {
    //  set up ComboBoxes

    ComboBox1->Text = "Aberration Spots";

    ComboBox2->Clear();
    ComboBox2->Text = "Axial";

                   ComboBox2->Items->Add("Axial");
    if(main_field) ComboBox2->Items->Add("Main Field");
    if(sub_field)  ComboBox2->Items->Add("Sub Field");
    if(tert_field) ComboBox2->Items->Add("Tertiary Field");

    if(main_field || sub_field || tert_field)
        ComboBox2->Items->Add("Specified Position");

    Label15->Enabled = false;
    Edit11->Enabled  = false;
    UpDown2->Enabled = false;

    if(shaped_beam)
    {
        Label3->Enabled = true;
        ComboBox3->Text = "Square";
        ComboBox3->Enabled = true;
        Label5->Enabled = true;
        Edit2->Enabled = true;
        Edit3->Enabled = true;
        Label10->Enabled = true;

        Label14->Enabled = true;
        Edit10->Enabled  = true;
        UpDown1->Enabled = true;
    }
    else
    {
        Label3->Enabled = false;
        ComboBox3->Text = "";
        ComboBox3->Enabled = false;
        Label5->Enabled = false;
        Edit2->Enabled = false;
        Edit3->Enabled = false;
        Label10->Enabled = false;

        Label14->Enabled = false;
        Edit10->Enabled  = false;
        UpDown1->Enabled = false;
    }


    Edit1->Text  = String(InputData[AI]->IcsData.alpha*1.0e3);
    Edit14->Text = String(InputData[AI]->IcsData.dvv);

    if(ComboBox3->Text == "Square")
    {
        Edit2->Text = String(InputData[AI]->IcsData.xb*1.0e6);
        Edit3->Text = String(InputData[AI]->IcsData.yb*1.0e6);
    }
    else if(ComboBox3->Text == "Round")
        Edit2->Text = String(InputData[AI]->IcsData.xb*1.0e6);
    else
    {
        Edit2->Text = "";
        Edit3->Text = "";
    }

    if(main_field)
    {
        Edit4->Text = String(InputData[AI]->IcsData.xm*1.0e6);
        Edit5->Text = String(InputData[AI]->IcsData.ym*1.0e6);
    }
    else
    {
        Edit4->Text = "0.0";
        Edit5->Text = "0.0";
    }

    Label6->Visible  = false;
    Edit4->Visible   = false;
    Edit5->Visible   = false;
    Label11->Visible = false;

    if(sub_field)
    {
        Edit6->Text = String(InputData[AI]->IcsData.xs*1.0e6);
        Edit7->Text = String(InputData[AI]->IcsData.ys*1.0e6);
    }
    else
    {
        Edit6->Text = "0.0";
        Edit7->Text = "0.0";
    }

    Label7->Visible  = false;
    Edit6->Visible   = false;
    Edit7->Visible   = false;
    Label12->Visible = false;

    if(tert_field)
    {
        Edit8->Text = String(InputData[AI]->IcsData.xt*1.0e6);
        Edit9->Text = String(InputData[AI]->IcsData.yt*1.0e6);
    }
    else
    {
        Edit8->Text = "0.0";
        Edit9->Text = "0.0";
    }

    Label8->Visible  = false;
    Edit8->Visible   = false;
    Edit9->Visible   = false;
    Label13->Visible = false;

    Edit15->Text = String(InputData[AI]->IcsData.kray);
    Edit16->Text = String(InputData[AI]->IcsData.kbin);

    Edit17->Text = "0.0";

    CheckBox1->Checked = true;
  }
  else
  {
    //  set up ComboBoxes

    ComboBox1->Text = InputData[AI]->ComboBox1_Text;

    ComboBox2->Clear();
    ComboBox2->Text = InputData[AI]->ComboBox2_Text;

    if(ComboBox1->Text == "Aberration Spots")
    {
                       ComboBox2->Items->Add("Axial");
        if(main_field) ComboBox2->Items->Add("Main Field");
        if(sub_field)  ComboBox2->Items->Add("Sub Field");
        if(tert_field) ComboBox2->Items->Add("Tertiary Field");
    }

    if(main_field || sub_field || tert_field)
        ComboBox2->Items->Add("Specified Position");

    Label15->Enabled = InputData[AI]->Label15_Enabled;
    Edit11->Enabled  = InputData[AI]->Edit11_Enabled;
    UpDown2->Enabled = InputData[AI]->UpDown2_Enabled;

    if(shaped_beam)
    {
        Label3->Enabled = true;
        ComboBox3->Text = InputData[AI]->ComboBox3_Text;
        ComboBox3->Enabled = true;
        Label5->Enabled = true;
        Edit2->Enabled = true;
        Edit3->Enabled = true;
        Label10->Enabled = true;

        Label14->Enabled = true;
        Edit10->Enabled  = true;
        UpDown1->Enabled = true;
    }
    else
    {
        Label3->Enabled = false;
        ComboBox3->Text = "";
        ComboBox3->Enabled = false;
        Label5->Enabled = false;
        Edit2->Enabled = false;
        Edit3->Enabled = false;
        Label10->Enabled = false;

        Label14->Enabled = false;
        Edit10->Enabled  = false;
        UpDown1->Enabled = false;
    }


    Edit1->Text  = InputData[AI]->Edit1_Text;
    Edit14->Text = InputData[AI]->Edit14_Text;
    Edit17->Text = InputData[AI]->Edit17_Text;

    if(ComboBox3->Text == "Square")
    {
        Edit2->Text = InputData[AI]->Edit2_Text;
        Edit3->Text = InputData[AI]->Edit3_Text;
    }
    else if(ComboBox3->Text == "Round")
        Edit2->Text = InputData[AI]->Edit2_Text;
    else
    {
        Edit2->Text = "";
        Edit3->Text = "";
    }

    if(main_field)
    {
        Edit4->Text = InputData[AI]->Edit4_Text;
        Edit5->Text = InputData[AI]->Edit5_Text;
    }
    else
    {
        Edit4->Text = "0.0";
        Edit5->Text = "0.0";
    }

    Label6->Visible  = InputData[AI]->Label6_Visible;
    Edit4->Visible   = InputData[AI]->Edit4_Visible;
    Edit5->Visible   = InputData[AI]->Edit5_Visible;
    Label11->Visible = InputData[AI]->Label11_Visible;

    if(sub_field)
    {
        Edit6->Text = InputData[AI]->Edit6_Text;
        Edit7->Text = InputData[AI]->Edit7_Text;
    }
    else
    {
        Edit6->Text = "0.0";
        Edit7->Text = "0.0";
    }

    Label7->Visible  = InputData[AI]->Label7_Visible;
    Edit6->Visible   = InputData[AI]->Edit6_Visible;
    Edit7->Visible   = InputData[AI]->Edit7_Visible;
    Label12->Visible = InputData[AI]->Label12_Visible;

    if(tert_field)
    {
        Edit8->Text = InputData[AI]->Edit8_Text;
        Edit9->Text = InputData[AI]->Edit9_Text;
    }
    else
    {
        Edit8->Text = "0.0";
        Edit9->Text = "0.0";
    }

    Label8->Visible  = InputData[AI]->Label8_Visible;
    Edit8->Visible   = InputData[AI]->Edit8_Visible;
    Edit9->Visible   = InputData[AI]->Edit9_Visible;
    Label13->Visible = InputData[AI]->Label13_Visible;

    Label22->Visible = InputData[AI]->Label22_Visible;
    Label23->Visible = InputData[AI]->Label23_Visible;
    Edit15->Text = InputData[AI]->Edit15_Text;
    Edit16->Text = InputData[AI]->Edit16_Text;


    CheckBox1->Checked = InputData[AI]->CheckBox1_Checked;
    Label17->Visible   = InputData[AI]->Label17_Visible;
    Edit13->Visible    = InputData[AI]->Edit13_Visible;
  }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::ComboBox1Click(TObject *Sender)
{
    if(ComboBox1->Text == "Aberration Spots")
    {
// HL 4/3/05
        ComboBox2->Clear();
        ComboBox2->Text = "Axial";

                       ComboBox2->Items->Add("Axial");
        if(main_field) ComboBox2->Items->Add("Main Field");
        if(sub_field)  ComboBox2->Items->Add("Sub Field");
        if(tert_field) ComboBox2->Items->Add("Tertiary Field");

        if(main_field || sub_field || tert_field)
                ComboBox2->Items->Add("Specified Position");

        InputData[AI]->IcsData.PlotEffect = "Spot";

        if(shaped_beam)
        {
                Label14->Enabled = true;
                Edit10->Enabled  = true;
                UpDown1->Enabled = true;
        }
        else
        {
                Label14->Enabled = false;
                Edit10->Enabled  = false;
                UpDown1->Enabled = false;
        }

        if(main_field || sub_field || tert_field)
        {
                Label15->Enabled = true;
                Edit11->Enabled  = true;
                UpDown2->Enabled = true;
        }
        else
        {
                Label15->Enabled = false;
                Edit11->Enabled  = false;
                UpDown2->Enabled = false;
        }

        Label16->Enabled = true;
        Edit12->Enabled  = true;
        UpDown3->Enabled = true;

        Label22->Visible = false;
        Label23->Visible = false;
        Edit15->Visible = false;
        Edit16->Visible = false;
    }
    else if(ComboBox1->Text == "Current Density Contours")
    {
//  HL 4/3/05
        ComboBox2->Clear();
        ComboBox2->Text = "Axial";

        ComboBox2->Items->Add("Axial");
        if(main_field || sub_field || tert_field)
                ComboBox2->Items->Add("Specified Position");

        InputData[AI]->IcsData.PlotEffect = "Current";

        Label14->Enabled = false;
        Edit10->Enabled  = false;
        UpDown1->Enabled = false;

        Label15->Enabled = false;
        Edit11->Enabled  = false;
        UpDown2->Enabled = false;

        Label16->Enabled = false;
        Edit12->Enabled  = false;
        UpDown3->Enabled = false;

        Label22->Visible = true;
        Label23->Visible = true;
        Edit15->Visible = true;
        Edit16->Visible = true;
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::ComboBox2Click(TObject *Sender)
{
    if(ComboBox2->Text == "Axial")
    {
        InputData[AI]->IcsData.PlotType = "Axial";

        Label6->Visible  = false;
        Edit4->Visible   = false;
        Edit5->Visible   = false;
        Label11->Visible = false;

        Label7->Visible  = false;
        Edit6->Visible   = false;
        Edit7->Visible   = false;
        Label12->Visible = false;

        Label8->Visible  = false;
        Edit8->Visible   = false;
        Edit9->Visible   = false;
        Label13->Visible = false;

        Label15->Enabled = false;
        Edit11->Enabled  = false;
        UpDown2->Enabled = false;
    }
    else if(ComboBox2->Text == "Main Field")
    {
        InputData[AI]->IcsData.PlotType = "Main Field";

        Label6->Caption = "Main Field Size";

        Label6->Visible  = true;
        Edit4->Visible   = true;
        Edit5->Visible   = true;
        Label11->Visible = true;

        Label7->Visible  = false;
        Edit6->Visible   = false;
        Edit7->Visible   = false;
        Label12->Visible = false;

        Label8->Visible  = false;
        Edit8->Visible   = false;
        Edit9->Visible   = false;
        Label13->Visible = false;

        Label15->Enabled = true;
        Edit11->Enabled  = true;
        UpDown2->Enabled = true;
    }
    else if(ComboBox2->Text == "Sub Field")
    {
        InputData[AI]->IcsData.PlotType = "Sub Field";

        Label6->Caption = "Main Field Vector (xm, ym)";

        Label7->Caption = "Sub Field Size";

        Label6->Visible  = true;
        Edit4->Visible   = true;
        Edit5->Visible   = true;
        Label11->Visible = true;

        Label7->Visible  = true;
        Edit6->Visible   = true;
        Edit7->Visible   = true;
        Label12->Visible = true;

        Label8->Visible  = false;
        Edit8->Visible   = false;
        Edit9->Visible   = false;
        Label13->Visible = false;

        Label15->Enabled = true;
        Edit11->Enabled  = true;
        UpDown2->Enabled = true;
    }
    else if(ComboBox2->Text == "Tertiary Field")
    {
        InputData[AI]->IcsData.PlotType = "Tertiary Field";

        Label6->Caption = "Main Field Vector (xm, ym)";

        Label7->Caption = "Sub Field Vector (xs, ys)";

        Label8->Caption = "Tertiary Field Size";

        Label6->Visible  = true;
        Edit4->Visible   = true;
        Edit5->Visible   = true;
        Label11->Visible = true;

        Label7->Visible  = true;
        Edit6->Visible   = true;
        Edit7->Visible   = true;
        Label12->Visible = true;

        Label8->Visible  = true;
        Edit8->Visible   = true;
        Edit9->Visible   = true;
        Label13->Visible = true;

        Label15->Enabled = true;
        Edit11->Enabled  = true;
        UpDown2->Enabled = true;
    }
    else if(ComboBox2->Text == "Specified Position")
    {
        InputData[AI]->IcsData.PlotType = "Specified Position";

        if(main_field)
        {
            Label6->Caption = "Main Field Vector (xm, ym)";

            Label6->Visible  = true;
            Edit4->Visible   = true;
            Edit5->Visible   = true;
            Label11->Visible = true;
        }

        if(sub_field)
        {
            Label7->Caption = "Sub Field Vector (xs, ys)";

            Label7->Visible  = true;
            Edit6->Visible   = true;
            Edit7->Visible   = true;
            Label12->Visible = true;
        }

        if(tert_field)
        {
            Label8->Caption = "Tertiary Field Vector (xt, yt)";

            Label8->Visible  = true;
            Edit8->Visible   = true;
            Edit9->Visible   = true;
            Label13->Visible = true;
        }

        Label15->Enabled = false;
        Edit11->Enabled  = false;
        UpDown2->Enabled = false;
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::ComboBox3Click(TObject *Sender)
{
        if(ComboBox3->Text == "Square")
        {
                InputData[AI]->IcsData.BeamShape = "Square";
                Edit3->Visible = true;
                Label5->Caption = "Beam Size at Image Plane";
        }
        else if(ComboBox3->Text == "Round")
        {
                InputData[AI]->IcsData.BeamShape = "Round";
                Edit3->Visible = false;
                Label5->Caption = "Beam Diameter at Image Plane";
        }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::CheckBox1Click(TObject *Sender)
{
        if(CheckBox1->Checked == true)
        {
                InputData[AI]->IcsData.AutoScale = "On";

                Label17->Visible = false;
                Label19->Visible = false;
                Edit13->Visible  = false;
        }
        else
        {
                InputData[AI]->IcsData.AutoScale = "Off";

                Label17->Visible = true;
                Label19->Visible = true;
                Edit13->Visible  = true;
                Edit13->Text = String(InputData[AI]->IcsData.scale*1.0e6);
        }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Button1Click(TObject *Sender)
{
    TCursor Save_Cursor = Screen->Cursor;
    Screen->Cursor = crHourGlass;    // Show hourglass cursor
    int FS=0;

    try
    {
        if(InputData[AI]->DataType == "RES")
        {
                int dot_pos = InputData[AI]->Caption.Pos('.');

                InputData[AI]->OutputResName = InputData[AI]->Caption.Delete(dot_pos+1, 3) + "res";
                InputData[AI]->OutputSpoName = InputData[AI]->Caption.Delete(dot_pos+1, 3) + "spo";
        }

        InputData[AI]->spo_file = fopen(InputData[AI]->OutputSpoName.c_str(), "w");

        Get_IcsData();
        Store_IcsData();


        if(InputData[AI]->DataType == "RES")
        {
          Plot_Aberration_Effect(InputData[AI]->Image1, 1, FS);
          InputData[AI]->ScrollBox1->Visible = true;
          InputData[AI]->Panel1->Visible = true;
          InputData[AI]->Panel5->Visible = true;
        }
        else
        {
          Plot_Aberration_Effect(InputData[AI]->Image2, 1, FS);
        }

        if(InputData[AI]->IcsData.PlotEffect == "Spot")
        {
                Write_Spot_Parameters();
                fclose(InputData[AI]->spo_file);
        }
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    Screen->Cursor = Save_Cursor; // always restore the cursor
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Get_IcsData()
{
    if(ComboBox1->Text == "Aberration Spots")
        InputData[AI]->IcsData.PlotEffect = "Spot";
    else if(ComboBox1->Text == "Current Density Contours")
        InputData[AI]->IcsData.PlotEffect = "Current";

    InputData[AI]->IcsData.PlotType = ComboBox2->Text;


    if(Edit1->Text.Length() > 0)
    {
      if(Check_Valid_Data (Edit1->Text))
        InputData[AI]->IcsData.alpha = Edit1->Text.ToDouble()*1.0e-3;
      else
      {
        Edit1->Font->Color = clRed;
        throw Exception(": Invalid value for Beam Half Angle");
      }
    }

    if(Edit2->Text.Length() > 0)
    {
      if(Check_Valid_Data (Edit2->Text))
        InputData[AI]->IcsData.xb = Edit2->Text.ToDouble()*1.0e-6;
      else
      {
        Edit2->Font->Color = clRed;
        throw Exception(": Invalid value for Beam Size");
      }
    }

    if(Edit3->Text.Length() > 0)
    {
      if(Check_Valid_Data (Edit3->Text))
        InputData[AI]->IcsData.yb = Edit3->Text.ToDouble()*1.0e-6;
      else
      {
        Edit3->Font->Color = clRed;
        throw Exception(": Invalid value for Beam Size");
      }
    }

    if(Edit4->Text.Length() > 0)
    {
      if(Check_Valid_Data (Edit4->Text))
        InputData[AI]->IcsData.xm = Edit4->Text.ToDouble()*1.0e-6;
      else
      {
        Edit4->Font->Color = clRed;
        throw Exception(": Invalid value for Main Field");
      }
    }

    if(Edit5->Text.Length() > 0)
    {
      if(Check_Valid_Data (Edit5->Text))
        InputData[AI]->IcsData.ym = Edit5->Text.ToDouble()*1.0e-6;
      else
      {
        Edit5->Font->Color = clRed;
        throw Exception(": Invalid value for Main Field");
      }
    }

    if(Edit6->Text.Length() > 0)
    {
      if(Check_Valid_Data (Edit6->Text))
        InputData[AI]->IcsData.xs = Edit6->Text.ToDouble()*1.0e-6;
      else
      {
        Edit6->Font->Color = clRed;
        throw Exception(": Invalid value for Sub Field");
      }
    }

    if(Edit7->Text.Length() > 0)
    {
      if(Check_Valid_Data (Edit7->Text))
        InputData[AI]->IcsData.ys = Edit7->Text.ToDouble()*1.0e-6;
      else
      {
        Edit7->Font->Color = clRed;
        throw Exception(": Invalid value for Sub Field");
      }
    }

    if(Edit8->Text.Length() > 0)
    {
      if(Check_Valid_Data (Edit8->Text))
        InputData[AI]->IcsData.xt = Edit8->Text.ToDouble()*1.0e-6;
      else
      {
        Edit8->Font->Color = clRed;
        throw Exception(": Invalid value for Tertiary Field");
      }
    }

    if(Edit9->Text.Length() > 0)
    {
      if(Check_Valid_Data (Edit9->Text))
        InputData[AI]->IcsData.yt = Edit9->Text.ToDouble()*1.0e-6;
      else
      {
        Edit9->Font->Color = clRed;
        throw Exception(": Invalid value for Tertiary Field");
      }
    }

    if(Edit17->Text.Length() > 0)
    {
      if(Check_Valid_Data (Edit17->Text))
        InputData[AI]->IcsData.dfd = Edit17->Text.ToDouble()*1.0e-6;
      else
      {
        Edit17->Font->Color = clRed;
        throw Exception(": Invalid value for Defocus Distance");
      }
    }

    if(Edit14->Text.Length() > 0)
    {
      if(Check_Valid_Data (Edit14->Text))
      {
        InputData[AI]->IcsData.dvv = fabs( Edit14->Text.ToDouble() );
        InputData[AI]->IcsData.dvv0 = InputData[AI]->IcsData.dvv;
      }
      else
      {
        Edit14->Font->Color = clRed;
        throw Exception(": Invalid value for Energy Spread");
      }
    }

    if(Edit13->Text.Length() > 0)
    {
      if(Check_Valid_Data (Edit13->Text))
        InputData[AI]->IcsData.scale = Edit13->Text.ToDouble()*1.0e-6;
      else
      {
        Edit13->Font->Color = clRed;
        throw Exception(": Invalid value for Aberration Scale");
      }
    }

    InputData[AI]->IcsData.nsb = Edit10->Text.ToInt();

    InputData[AI]->IcsData.ngrid = Edit11->Text.ToInt();

    InputData[AI]->IcsData.nchro = Edit12->Text.ToInt();

    if(Edit15->Text.Length() > 0)
    {
      if(Check_Valid_Data (Edit15->Text))
        InputData[AI]->IcsData.kray = Edit15->Text.ToInt();
      else
      {
        Edit15->Font->Color = clRed;
        throw Exception(": Invalid value for Number of Particles");
      }
    }

    if(Edit16->Text.Length() > 0)
    {
      if(Check_Valid_Data (Edit16->Text))
      {
        InputData[AI]->IcsData.kbin = Edit16->Text.ToInt();
        InputData[AI]->IcsData.kbinm = InputData[AI]->IcsData.kbin*InputData[AI]->IcsData.kbin;
      }
      else
      {
        Edit16->Font->Color = clRed;
        throw Exception(": Invalid value for Number of Bins");
      }
    }

    //  check Ics Data

    if(InputData[AI]->IcsData.alpha <= 0.0)
        throw Exception(": Beam Half Angle <= 0.0");

    if(InputData[AI]->IcsData.xb < 0.0)
    {
     if(InputData[AI]->IcsData.BeamShape == "Round")
        throw Exception(": Shaped Beam Radius rb < 0.0");
     else
        throw Exception(": Shaped Beam Size xb < 0.0");
    }

    if(InputData[AI]->IcsData.yb < 0.0)
        throw Exception(": Shaped Beam Size yb < 0.0");

    if(InputData[AI]->IcsData.xm < 0.0 && InputData[AI]->IcsData.PlotType == "Main Field")
        throw Exception(": Main Field Size xm < 0.0");

    if(InputData[AI]->IcsData.ym < 0.0 && InputData[AI]->IcsData.PlotType == "Main Field")
        throw Exception(": Main Field Size ym < 0.0");

    if(InputData[AI]->IcsData.xs < 0.0 && InputData[AI]->IcsData.PlotType == "Sub Field")
        throw Exception(": Sub Field Size xs < 0.0");

    if(InputData[AI]->IcsData.ys < 0.0 && InputData[AI]->IcsData.PlotType == "Sub Field")
        throw Exception(": Sub Field Size ys < 0.0");

    if(InputData[AI]->IcsData.xt < 0.0)
        throw Exception(": Tertiary Field Size xt < 0.0");

    if(InputData[AI]->IcsData.yt < 0.0)
        throw Exception(": Tertiary Field Size yt < 0.0");

    if(InputData[AI]->IcsData.AutoScale == "Off" && InputData[AI]->IcsData.scale <= 0.0)
        throw Exception(": Aberration Scale <= 0.0");

    if(InputData[AI]->IcsData.nsb <= 0)
        throw Exception(": Number of Shaped-Beam Spots <= 0");

    if(InputData[AI]->IcsData.ngrid <= 0)
        throw Exception(": Number of Field Spots <= 0");

    if(InputData[AI]->IcsData.dvv == 0.0) InputData[AI]->IcsData.nchro = 1;
    else if( InputData[AI]->IcsData.nchro < 3 || !(InputData[AI]->IcsData.nchro % 2) )
        throw Exception(": Number of Energies should be an odd number >= 3");

    InputData[AI]->IcsData.dvv /= InputData[AI]->IcsData.vi;

    if(ComboBox1->Text == "Current Density Contour")

    //  reset energy spread from FWHM to 2*(1/e) value

        InputData[AI]->IcsData.dvv *= 1.201122409;

    if(InputData[AI]->IcsData.nchro > 1)
        InputData[AI]->IcsData.dvv_step = InputData[AI]->IcsData.dvv/(double)(InputData[AI]->IcsData.nchro - 1);

}
//---------------------------------------------------------------------------
//  HL 4/3/05
void __fastcall TIcsForm::Store_IcsData()
{
    InputData[AI]->ComboBox1_Text = ComboBox1->Text;
    InputData[AI]->ComboBox2_Text = ComboBox2->Text;

    InputData[AI]->Label15_Enabled = Label15->Enabled;
    InputData[AI]->Edit11_Enabled  = Edit11->Enabled;
    InputData[AI]->UpDown2_Enabled = UpDown2->Enabled;

    InputData[AI]->ComboBox3_Text  = ComboBox3->Text;

    InputData[AI]->Edit1_Text  = Edit1->Text;
    InputData[AI]->Edit14_Text = Edit14->Text;
    InputData[AI]->Edit17_Text = Edit17->Text;

    InputData[AI]->Edit2_Text  = Edit2->Text;
    InputData[AI]->Edit3_Text  = Edit3->Text;

    InputData[AI]->Edit4_Text  = Edit4->Text;
    InputData[AI]->Edit5_Text  = Edit5->Text;

    InputData[AI]->Label6_Visible  = Label6->Visible;
    InputData[AI]->Edit4_Visible   = Edit4->Visible;
    InputData[AI]->Edit5_Visible   = Edit5->Visible;
    InputData[AI]->Label11_Visible = Label11->Visible;

    InputData[AI]->Edit6_Text      = Edit6->Text;
    InputData[AI]->Edit7_Text      = Edit7->Text;

    InputData[AI]->Label7_Visible  = Label7->Visible;
    InputData[AI]->Edit6_Visible   = Edit6->Visible;
    InputData[AI]->Edit7_Visible   = Edit7->Visible;
    InputData[AI]->Label12_Visible = Label12->Visible;

    InputData[AI]->Edit8_Text      = Edit8->Text;
    InputData[AI]->Edit9_Text      = Edit9->Text;

    InputData[AI]->Label8_Visible  = Label8->Visible;
    InputData[AI]->Edit8_Visible   = Edit8->Visible;
    InputData[AI]->Edit9_Visible   = Edit9->Visible;
    InputData[AI]->Label13_Visible = Label13->Visible;

    InputData[AI]->Label22_Visible = Label22->Visible;
    InputData[AI]->Label23_Visible = Label23->Visible;
    InputData[AI]->Edit15_Text     = Edit15->Text;
    InputData[AI]->Edit16_Text     = Edit16->Text;

    InputData[AI]->CheckBox1_Checked = CheckBox1->Checked;
    InputData[AI]->Label17_Visible   = Label17->Visible;
    InputData[AI]->Edit13_Visible    = Edit13->Visible;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Plot_Aberration_Effect(TImage* Image1, int kc, int FS)
{
        AI = OpticsAber->FindIndexOfActiveFile();

        Get_Aberration_Coefficients();

        if(IcsData.PlotEffect == "Spot")
        {
            if(InputData[AI]->DataType == "RES")
            {
             InputData[AI]->Panel1->Caption = "SPOTS";
             InputData[AI]->Panel5->Caption = "Aberration Spot Diagram";
            }
            else
            {
             InputData[AI]->Panel2->Caption = "SPOTS";
             InputData[AI]->Panel6->Caption = "Aberration Spot Diagram";
            }

            Plot_Spot_Diagram(Image1, kc, FS);
        }
        else if(IcsData.PlotEffect == "Current")
        {
            if(InputData[AI]->DataType == "RES")
            {
             InputData[AI]->Panel1->Caption = "CURRENT";
             InputData[AI]->Panel5->Caption = "Current Density Contours";
            }
            else
            {
             InputData[AI]->Panel2->Caption = "CURRENT";
             InputData[AI]->Panel6->Caption = "Current Density Contours";
            }

            Plot_Current_Density_Contour(Image1, kc, FS);
        }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Get_Aberration_Coefficients()
{
        int i, j, k;

        IcsData.PlotEffect = InputData[AI]->IcsData.PlotEffect;

        IcsData.PlotType   = InputData[AI]->IcsData.PlotType;

        IcsData.alpha      = InputData[AI]->IcsData.alpha;

        IcsData.xb         = InputData[AI]->IcsData.xb;

        IcsData.yb         = InputData[AI]->IcsData.yb;

        IcsData.xm         = InputData[AI]->IcsData.xm;

        IcsData.ym         = InputData[AI]->IcsData.ym;

        IcsData.xs         = InputData[AI]->IcsData.xs;

        IcsData.ys         = InputData[AI]->IcsData.ys;

        IcsData.xt         = InputData[AI]->IcsData.xt;

        IcsData.yt         = InputData[AI]->IcsData.yt;

        IcsData.dfd        = InputData[AI]->IcsData.dfd;

        IcsData.dvv        = InputData[AI]->IcsData.dvv;
        IcsData.dvv0       = InputData[AI]->IcsData.dvv0;

        IcsData.nchro      = InputData[AI]->IcsData.nchro;
        IcsData.dvv_step   = InputData[AI]->IcsData.dvv_step;

        IcsData.nsb        = InputData[AI]->IcsData.nsb;

        IcsData.ngrid      = InputData[AI]->IcsData.ngrid;

        IcsData.kray       = InputData[AI]->IcsData.kray;

        IcsData.kbin       = InputData[AI]->IcsData.kbin;
        IcsData.kbinm      = IcsData.kbin*IcsData.kbin;

        IcsData.AutoScale  = InputData[AI]->IcsData.AutoScale;

        IcsData.scale      = InputData[AI]->IcsData.scale;

        IcsData.nring      = InputData[AI]->IcsData.nring;
        IcsData.ndot       = InputData[AI]->IcsData.ndot;

        IcsData.nseed      = InputData[AI]->IcsData.nseed;
        IcsData.BeamShape  = InputData[AI]->IcsData.BeamShape;

        for(i=1; i <= 5; ++i)
        {
                wabc[i] = InputData[AI]->abers.wabc[i];

                for(j=1; j <= 5; ++j)
                        for(k=1; k <= 5; ++k)
                        {
                                wabn[i][j][k] = InputData[AI]->abers.wabn[i][j][k];
                                wab4[i][j][k] = InputData[AI]->abers.wab4[i][j][k];
                        }
        }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Plot_Spot_Diagram(TImage* Image1, int kc, int FS)
{
    Set_Ray_Positions();

    Set_Ray_Slopes();

    Compute_3rd_Order_AP();

    Set_Required_Spot_Scale();

    Plot_Spots(Image1, kc, FS);
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Set_Ray_Slopes()
{
    int    i, j, nd, ns;
    double pi2, al, dal, dth, theta;

    pi2 = 8.0 *atan(1.0);
    dal = IcsData.alpha/(double)IcsData.nring;

    //  set the number of dots of each spot

    num_dot = IcsData.ndot*IcsData.nring*(IcsData.nring+1)/2 + 1;

    //  allocate memory for si[]

    si = new Complex[num_dot+1];

    // set first slope to zero

    si[1] = W0;

    ns = 1;
    al = 0.0;

    //  loop for each radial subdivision

    for (j = 1; j <= IcsData.nring; ++j)
    {
        al += dal;
        nd  = 6 * j;
        dth = pi2 / (double)nd;

        //  loop for each angular subdivision

        theta = -dth;
        for (i = 1; i <= nd; ++i)
        {
            theta += dth;
            si[++ns] = al * Complex( cos(theta), sin(theta) );
        }
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Set_Ray_Positions()
{

    int    i, j, k, n_xcentre;
    double dx, dy, xi0, yi;
    double rb, drb, dth, rb_i, theta_j, xi_j, yi_j;
    double *x_start, *y_start, *dxi, *dyi,
           *dtheta, *theta_start, *theta_end;

    wbi         = NULL;
    x_start     = NULL;
    y_start     = NULL;
    dxi         = NULL;
    dyi         = NULL;
    dtheta      = NULL;
    theta_start = NULL;
    theta_end   = NULL;

    //  initialise num_sb = 1
    //  (the number of spots inside one shaped beam pattern)

    num_sb = 1;

    //  for round beam shape

    if(IcsData.BeamShape == "Round")
    {
        //  allocate memory for wbi[]

        wbi         = new Complex[IcsData.nsb*IcsData.nsb + 1];
        x_start     = new double[IcsData.nsb + 1];
        y_start     = new double[IcsData.nsb + 1];
        dxi         = new double[IcsData.nsb + 1];
        dyi         = new double[IcsData.nsb + 1];
        dtheta      = new double[IcsData.nsb + 1];
        theta_start = new double[IcsData.nsb + 1];
        theta_end   = new double[IcsData.nsb + 1];

        if(IcsData.xb == 0.0)
        {
            wbi[1] = W0;
            return;
        }


        num_sb = 0;

        rb  = IcsData.xb;
        drb = 2.0*rb        / (double)(IcsData.nsb-1);
        dth = 2.0*atan(1.0) / (double)(IcsData.nsb-1);

        theta_start[1] = 5.0*atan(1.0);
        theta_end  [1] = 7.0*atan(1.0);

        n_xcentre = (IcsData.nsb-1)/2 + 1;

        for(i=1; i <= IcsData.nsb; ++i)
        {
            if(i > 1)
            {
                theta_start[i] = theta_start[i-1] - dth;
                theta_end  [i] = theta_end  [i-1] + dth;
                if( theta_end[i] > 8.0*atan(1.0) )
                    theta_end[i] -= 8.0*atan(1.0);
            }
            dtheta[i] = fabs(theta_end[i] - theta_start[i])
                       /(double)(IcsData.nsb-1);

            if(i < n_xcentre) rb_i = rb - (double)(i-1) * drb;
            else if(i > n_xcentre)
            {
                k = i - n_xcentre;
                rb_i    = (double)k * drb;
            }

            if(i > 1 && i < IcsData.nsb)
            {
                x_start[i] = rb * cos(theta_start[i]);
                y_start[i] = rb * sin(theta_start[i]);
                dxi[i] = 2.0*fabs(x_start[i]) / (double)(IcsData.nsb-1);
                dyi[i] = (rb_i-fabs(y_start[i])) / (double)((IcsData.nsb-1)/2);

                xi_j = x_start[i] - dxi[i];
                if(i < n_xcentre)      yi_j = y_start[i] + dyi[i];
                else if(i > n_xcentre) yi_j = y_start[i] - dyi[i];
            }

            for(j=1; j <= IcsData.nsb; ++j)
            {
                ++num_sb;

                if(i == 1 || i == IcsData.nsb)
                {
                    if(i == 1)
                        theta_j = theta_start[i] + (double)(j-1)*dtheta[i];
                    else if(i == IcsData.nsb)
                        theta_j = theta_start[i] - (double)(j-1)*dtheta[i];

                    wbi[num_sb] = rb*Complex(cos(theta_j), sin(theta_j));
                }
                else if(i == n_xcentre)
                    wbi[num_sb] = Complex(-rb + (double)(j-1)*drb, 0.0);
                else
                {
                    xi_j += dxi[i];

                    if(i < n_xcentre)
                    {
                        if(j <= n_xcentre)  yi_j -= dyi[i];
                        else                yi_j += dyi[i];
                    }
                    else if(i > n_xcentre)
                    {
                        if(j <= n_xcentre)  yi_j += dyi[i];
                        else                yi_j -= dyi[i];
                    }
                    wbi[num_sb] = Complex(xi_j, yi_j);
                }
            }
        }
        delete[] x_start;
        delete[] y_start;
        delete[] dxi;
        delete[] dyi;
        delete[] dtheta;
        delete[] theta_start;
        delete[] theta_end;
    }
    else if(IcsData.BeamShape == "Square")
    {
        if(IcsData.xb == 0.0 && IcsData.yb == 0.0)
        {
            wbi = new Complex[2];
            wbi[1] = W0;
            return;
        }

        if(IcsData.xb != 0.0 && IcsData.yb == 0.0)
        {
            //  allocate memory for wbi[]

            wbi  = new Complex[IcsData.nsb*IcsData.nsb + 1];

            dx = IcsData.xb / (double)(IcsData.nsb-1);

            num_sb = 0;
            for(i=1; i <= IcsData.nsb; ++i)
             for(j=1; j <= IcsData.nsb; ++j)
                wbi[++num_sb] = Complex(-0.5*IcsData.xb+(double)(i-1)*dx, 0.0);
        }
        else if(IcsData.xb == 0.0 && IcsData.yb != 0.0)
        {
            //  allocate memory for wbi[]

            wbi  = new Complex[IcsData.nsb*IcsData.nsb + 1];

            dy = IcsData.yb / (double)(IcsData.nsb-1);

            num_sb = 0;
            for(i=1; i <= IcsData.nsb; ++i)
             for(j=1; j <= IcsData.nsb; ++j)
                wbi[++num_sb] = Complex(0.0, -0.5*IcsData.yb+(double)(i-1)*dy);
        }
        else if (IcsData.xb != 0.0 && IcsData.yb != 0.0)
        {
            //  allocate memory for wbi[]

            wbi  = new Complex[IcsData.nsb*IcsData.nsb + 1];

            dx = IcsData.xb / (double)(IcsData.nsb-1);
            dy = IcsData.yb / (double)(IcsData.nsb-1);

            num_sb = 0;

            yi = -0.5*IcsData.yb - dy;
            for(i=1; i <= IcsData.nsb; ++i)
            {
                yi += dy;
                xi0 = -0.5*IcsData.xb;

                for(j=1; j <= IcsData.nsb; ++j)
                    wbi[++num_sb] = Complex(xi0+(double)(j-1)*dx, yi);
            }
        }
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Compute_3rd_Order_AP()
{
    int     i, j, ksb, nx, ny, nc;
    double  xf, yf, dx, dy;
    Complex wm, ws, wt;

    //  set scan field size (xf, yf)

    if(IcsData.PlotType == "Main Field")
    {
        // for main-field deflection

        xf = IcsData.xm;
        yf = IcsData.ym;
    }
    else if(IcsData.PlotType == "Sub Field")
    {
        // for sub-field deflection

        xf = IcsData.xs;
        yf = IcsData.ys;
    }

    if(IcsData.PlotType == "Tertiary Field")
    {
        // for tertiary-field deflection

        xf = IcsData.xt;
        yf = IcsData.yt;
    }

    //  set the number of spot grids in x and y

    if(   IcsData.PlotType == "Axial"
       || IcsData.PlotType == "Specified Position" )
    {
        nx = 1;
        ny = 1;
    }
    else
    {
        nx = IcsData.ngrid;
        ny = IcsData.ngrid;
    }

    // set coordinates in scan field

    if(   IcsData.PlotType != "Axial"
       && IcsData.PlotType != "Specified Position")
    {
        dx = xf/(double)(IcsData.ngrid-1);
        dy = yf/(double)(IcsData.ngrid-1);


        xdef = new double[IcsData.ngrid+1];
        ydef = new double[IcsData.ngrid+1];

        xdef[1] = -0.5*xf;
        ydef[1] = -0.5*yf;
        for (i = 2; i < IcsData.ngrid; ++i)
        {
            xdef[i] = xdef[i-1] + dx;
            ydef[i] = ydef[i-1] + dy;
        }
        xdef[IcsData.ngrid] = 0.5*xf;
        ydef[IcsData.ngrid] = 0.5*yf;
    }

    //  set the number of spots

    num_spot = nx*ny;

    //  allocate memory for ap

    ap = new AberrationPolynomial[num_spot+1];

    //  loops for each position inside scan field at the image

    nc = 0;
    for (j = 1; j <= ny; ++j)
    for (i = 1; i <= nx; ++i)
    {
        ++nc;

        //  allocate memory for ap parameters

        ap[nc].wdi = new Complex[num_sb+1];
        ap[nc].was = new Complex[num_sb+1];
        ap[nc].wfc = new Complex[num_sb+1];
        ap[nc].wco1= new Complex[num_sb+1];
        ap[nc].wco2= new Complex[num_sb+1];
        ap[nc].wco3= new Complex[num_sb+1];
        ap[nc].spot_centre = new Complex[num_sb+1];

        ap[nc].wch2 = new Complex[num_sb+1];

        //  set main, sub and tertiary field vectors
        //  for the specified plot type

        if(IcsData.PlotType == "Axial")

            //  set main, sub, and tertiary field vecotrs = 0

            wm = ws = wt = W0;

        else if(IcsData.PlotType == "Main Field")
        {
            //  set main field vecotr

            wm = Complex (xdef[i], ydef[j]);

            //  set sub and tertiary field vecotrs = 0

            ws = wt = W0;
        }
        else if(IcsData.PlotType == "Sub Field")
        {

            //  set main and sub field vecotrs

            wm = Complex(IcsData.xm, IcsData.ym);
            ws = Complex(xdef[i], ydef[j]);

            //  set sub and tertiary field vecotrs = 0

            wt = W0;
        }
        else if(IcsData.PlotType == "Tertiary Field")
        {
            //  set main, sub, and tertiary field vecotrs

            wm = Complex(IcsData.xm, IcsData.ym);
            ws = Complex(IcsData.xs, IcsData.ys);
            wt = Complex(xdef[i], ydef[j]);
        }
        else if(IcsData.PlotType == "Specified Position")
        {
            //  set main, sub, and tertiary field vecotrs

            wm = Complex(IcsData.xm, IcsData.ym);
            ws = Complex(IcsData.xs, IcsData.ys);
            wt = Complex(IcsData.xt, IcsData.yt);
        }

        //  loop for each shpaed beam position

        for (ksb = 1; ksb <= num_sb; ++ksb)
            Set_Normal_AP (wm, ws, wt, nc, ksb);
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Set_Normal_AP
(Complex wm, Complex ws, Complex wt, int nc, int ksb)
{
    int     i, j, k, n1, n2;
    Complex wbmst[6], abn, abn2, ab4;

    // set shaped beam, main, sub, and tertiary field vectors

    if(num_sb > 1) wbmst[2] = wbi[ksb];
    wbmst[3] = wm;
    wbmst[4] = ws;
    wbmst[5] = wt;

    // set n1 and n2 for the start and end value in loops

    n1 = (num_sb == 1) ?  3  :  2;

    if (IcsData.PlotType == "Axial") n2 = (num_sb == 1) ? 1 : 2;
    else if (IcsData.PlotType == "Main Field")     n2 = 3;
    else if (IcsData.PlotType == "Sub Field")      n2 = 4;
    else if (IcsData.PlotType == "Tertiary Field") n2 = 5;
    else if (IcsData.PlotType == "Specified Position")
    {
        if(main_field) n2 = 3;
        if(sub_field)  ++n2;
        if(tert_field) ++n2;

        if (main_field + sub_field + tert_field == 0) n2 = (num_sb == 1) ? 1 : 2;
    }

    // calculate aberration polynomial

    // (spherical ab.)

    ap[nc].wsp = wabn[1][1][1];

    // (calculate distortion terms)

    ap[nc].wdi[ksb] = W0;

    if(IcsData.dfd != 0.0)
    {
        if(num_sb > 1)
            ap[nc].wdi[ksb] -= IcsData.dfd*InputData[AI]->parpro.wb_sli*wbi[ksb];

        ap[nc].wdi[ksb] -= IcsData.dfd*InputData[AI]->parpro.wm_sli*wm;
        ap[nc].wdi[ksb] -= IcsData.dfd*InputData[AI]->parpro.ws_sli*ws;
        ap[nc].wdi[ksb] -= IcsData.dfd*InputData[AI]->parpro.wt_sli*wt;
    }

    for (i = n1; i <= n2; ++i)
    for (j = n1; j <= n2; ++j)
    for (k = n1; k <= n2; ++k)
    {
        abn  = wabn[i][j][k];
        ab4  = wab4[i][j][k];

        if(abn != W0)
            ap[nc].wdi[ksb] += abn*wbmst[i]
                                  *wbmst[j]
                                  *conj(wbmst[k]);

        if(ab4 != W0)
            ap[nc].wdi[ksb] += ab4*conj(wbmst[i])
                                  *conj(wbmst[j])
                                  *conj(wbmst[k]);
    }
    ap[nc].spot_centre[ksb] = ap[nc].wdi[ksb];

    // (calculate astigmatism terms)

    ap[nc].was[ksb] = W0;
    for (i = n1; i <= n2; ++i)
    for (j = n1; j <= n2; ++j)
    {
        abn  = wabn[i][j][1];
        ab4  = wab4[1][i][j];

        if(abn != W0)
            ap[nc].was[ksb] += abn*wbmst[i]*wbmst[j];

        if(ab4 != W0)
            ap[nc].was[ksb] += ab4*conj(wbmst[i])*conj(wbmst[j]);
    }

    // (calculate field curvature terms)

    ap[nc].wfc[ksb] = Complex(-IcsData.dfd, 0.0);

    for (j = n1; j <= n2; ++j)
    for (k = n1; k <= n2; ++k)
    {
        abn = wabn[1][j][k];

        if(abn != W0)
            ap[nc].wfc[ksb] += abn*wbmst[j]*conj(wbmst[k]);
    }

    // (calculate coma terms)

    ap[nc].wco1[ksb] = ap[nc].wco2[ksb] = ap[nc].wco3[ksb] = W0;
    for (k = n1; k <= n2; ++k)
    {
        abn  = wabn[1][1][k];
        abn2 = wabn[1][k][1];
        ab4  = wab4[1][1][k];

        if(abn != W0)
            ap[nc].wco1[ksb] += abn*conj(wbmst[k]);

        if(abn2 != W0)
            ap[nc].wco2[ksb] += abn2*wbmst[k];

        if(ab4 != W0)
            ap[nc].wco3[ksb] += ab4*conj(wbmst[k]);
    }

    // calculate chromatic term

    ap[nc].wch1 = wabc[1];

    ap[nc].wch2[ksb] = W0;
    for (k = n1; k <= n2; ++k)
    {
        abn  = wabc[k];

        ap[nc].wch2[ksb] += abn*wbmst[k];
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Plot_Spots(TImage *Image1, int kc, int FS)
{
    int    width, height;
    String caption, title;

    TCanvas *pCanvas = Image1->Canvas;

    //  clear canvas

    width = Image1->Width;
    height= Image1->Height;

    TRect NewRect = Rect(0, 0, width, height);
    if(kc == 1)
        pCanvas->Brush->Color = clWhite;
    else
        pCanvas->Brush->Color = clBtnFace;
    pCanvas->FillRect(NewRect);

    //  set spot grid and scale bar length

    grid_length = (width < height) ? 0.5*(double)width : 0.5*(double)height;
    scale_length = grid_length;

    //  set and plot the plot box and spot grid

    Set_Plot_Box (Image1, box, 10, FS);
    Set_Spot_Grid (width, height);
    Draw_Plot_Box (pCanvas,  box[0], 0, FS);
    Draw_Spot_Grid (pCanvas, FS);


    //  plot spot shape at each position of scan field

    Plot_Spot_Shape(pCanvas, FS);

    //  draw scale bar

    Draw_Scale_Bar(pCanvas, width, height, FS);

    //  write title

//    Write_Box_Title(pCanvas, width, 4, title);
    Write_Box_Title(pCanvas, width, 4, IcsData.PlotType, FS);

    Write_Parameter_Table(pCanvas, width, height, FS);

    if(kc == 1)
    {
        Image1->Visible = true;
        Image1->Enabled = true;
    }
    else
    {
        Image1->Visible = false;
        Image1->Enabled = false;
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Set_Spot_Grid(int width, int height)
{
    int    i, j, n;
    double xf, yf, xyf_max;
    double xgc, ygc;

    xgc = 0.3*(double)width;
    ygc = 0.5*(double)height;

    //  initialize memory for shaped beam grid

    sgrid.nb = IcsData.nsb;
    sgrid.xb = new double[num_sb + 1];
    sgrid.yb = new double[num_sb + 1];
    for(i=1; i <= num_sb; ++i) sgrid.xb[i] = sgrid.yb[i] = 0.0;


    //  set scan field and shaped beam grid (if any)

    if(   IcsData.PlotType  == "Axial"
       || IcsData.PlotType  == "Specified Position" )
    {
        //  set a cross center

        sgrid.ng = 1;

        sgrid.xg = new double[sgrid.ng+1];
        sgrid.yg = new double[sgrid.ng+1];

        sgrid.xg[1] = xgc;
        sgrid.yg[1] = ygc;

        if(num_sb > 1)
        {
            //  set grid scale

            if(IcsData.BeamShape == "Round")
                grid_scale = 0.5*grid_length /IcsData.xb;
            else if(IcsData.BeamShape == "Square")
            {
//  HL 4/3/05
                if(IcsData.xb > IcsData.yb)
                        grid_scale = grid_length /IcsData.xb;
                else
                        grid_scale = grid_length /IcsData.yb;
            }

            for(i=1; i <= num_sb; ++i)
            {
                sgrid.xb[i] =  real(wbi[i])*grid_scale;
                sgrid.yb[i] = -imag(wbi[i])*grid_scale;
            }
        }
    }
    else
    {
        //  set scan field grid

        sgrid.ng = IcsData.ngrid;

        sgrid.xg = new double[IcsData.ngrid*IcsData.ngrid + 1];
        sgrid.yg = new double[IcsData.ngrid*IcsData.ngrid + 1];

        //  set grid scale

        xf = xdef[IcsData.ngrid] - xdef[1];
        yf = ydef[IcsData.ngrid] - ydef[1];
        xyf_max = (xf > yf) ? xf : yf;

        grid_scale = grid_length /xyf_max;

        n = 0;
        for(j=1; j <= IcsData.ngrid; ++j)
        for(i=1; i <= IcsData.ngrid; ++i)
        {
            sgrid.xg[++n] = xgc + xdef[i]*grid_scale;
            sgrid.yg[  n] = ygc - ydef[j]*grid_scale;
        }

        //  set shaped beam grid inside scan field using same scale

        if(num_sb > 1)
            for(i=1; i <= num_sb; ++i)
            {
                sgrid.xb[i] =  real(wbi[i])*grid_scale;
                sgrid.yb[i] = -imag(wbi[i])*grid_scale;
            }
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Draw_Spot_Grid(TCanvas *pCanvas, int FS)
{
    int    i, ng, nb, nstart, nend;
    double *xgb, *ygb;

    //  set pen's color to black and width to 1

    GUIPen(pCanvas, clBlack, 1, FS);

    //  draw spot grids

    if( ( IcsData.PlotType  == "Axial"
         || IcsData.PlotType  == "Specified Position" ) && num_sb == 1)
    {
        GUIMove(pCanvas, sgrid.xg[1]-40.0, sgrid.yg[1], FS);
        GUIDraw(pCanvas, sgrid.xg[1]+40.0, sgrid.yg[1], FS);
        GUIMove(pCanvas, sgrid.xg[1],      sgrid.yg[1]-40.0, FS);
        GUIDraw(pCanvas, sgrid.xg[1],      sgrid.yg[1]+40.0, FS);
    }
    else
    {
        // plot scan field grid

        if(sgrid.ng > 1)
        {

            //  plot x lines

            for(i=1; i <= sgrid.ng; ++i)
            {
                nstart = (i-1)*sgrid.ng + 1;
                nend   = i * sgrid.ng;
                Plot_Grid_Line
                (pCanvas, sgrid.xg, sgrid.yg, nstart, nend, 1, FS);
            }

            //  plot y lines

            for(i=1; i <= sgrid.ng; ++i)
            {
                nstart = i;
                nend   = i + (sgrid.ng-1) * sgrid.ng;
                Plot_Grid_Line
                (pCanvas, sgrid.xg, sgrid.yg, nstart, nend, sgrid.ng, FS);
            }
        }

        //  plot shaped beam grid inside scan field

        if(num_sb > 1)
        {
            xgb = new double[sgrid.nb*sgrid.nb+1];
            ygb = new double[sgrid.nb*sgrid.nb+1];

            for(ng=1; ng <= sgrid.ng*sgrid.ng; ++ng)
            {
                for(nb=1; nb <= sgrid.nb*sgrid.nb; ++nb)
                {
                    xgb[nb] = sgrid.xg[ng] + sgrid.xb[nb];
                    ygb[nb] = sgrid.yg[ng] + sgrid.yb[nb];
                }

                //  plot x lines

                for(i=1; i <= sgrid.nb; ++i)
                {
                    nstart = (i-1)*sgrid.nb + 1;
                    nend   = i * sgrid.nb;
                    Plot_Grid_Line
                    (pCanvas, xgb, ygb, nstart, nend, 1, FS);
                }

                //  plot y lines

                for(i=1; i <= sgrid.nb; ++i)
                {
                    nstart = i;
                    nend   = i + (sgrid.nb-1) * sgrid.nb;
                    Plot_Grid_Line
                    (pCanvas, xgb, ygb, nstart, nend, sgrid.nb, FS);
                }
            }
            delete[] xgb;
            delete[] ygb;
        }
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Plot_Spot_Shape(TCanvas *pCanvas, int FS)
{
    int i, j, ksb, kch, nc, nx, ny, n_ZeroDv;
    double *xspot, *yspot, *xg, *yg, *xsb, *ysb;
    double dvv;

    //  allocate memory for xspot[], yspot[], xsb[] and ysb[]

    xspot = new double[num_dot+1];
    yspot = new double[num_dot+1];
    xg    = new double[IcsData.ngrid*IcsData.ngrid+1];
    yg    = new double[IcsData.ngrid*IcsData.ngrid+1];
    xsb   = new double[num_sb+1];
    ysb   = new double[num_sb+1];

    //  set the number of spot grids in x and y

    if(   IcsData.PlotType == "Axial"
       || IcsData.PlotType == "Specified Position" )
    {
        nx = 1;
        ny = 1;
    }
    else
    {
        nx = IcsData.ngrid;
        ny = IcsData.ngrid;
    }

    //  set aberration scale

    ab_scale = grid_length/IcsData.scale;


    //  plot each spot

    nc = 0;
    n_ZeroDv = (IcsData.nchro-1)/2+1;
    for (j = 1; j <= ny; ++j)
    for (i = 1; i <= nx; ++i)
    {
        ++nc;

        //  loop for each shpaed beam position

        for (ksb = 1; ksb <= num_sb; ++ksb)
        {
            //  loop for each energy spread

            dvv = -0.5*IcsData.dvv-IcsData.dvv_step;

            for (kch = 1; kch <= IcsData.nchro; ++kch)
            {
                dvv += IcsData.dvv_step;

                if ( kch == n_ZeroDv )     GUIPen(pCanvas, clBlue,  1, FS);
                else if ( kch < n_ZeroDv ) GUIPen(pCanvas, clGreen, 1, FS);
                else                       GUIPen(pCanvas, clRed,   1, FS);

                Compute_Spot_Shape(xspot, yspot, dvv, nc, ksb);

                Plot_Each_Spot(pCanvas, xspot, yspot, nc, ksb, FS);


                if(kch == n_ZeroDv )
                {
                    //  store the distorted shaped beam grid

                    xsb[ksb] = xspot[1];
                    ysb[ksb] = yspot[1];

                    //  store the distorted scan field grid,
                    //  if no shaped beam

                    if(num_sb == 1)
                    {
                        xg[nc] = xspot[1];
                        yg[nc] = yspot[1];
                    }
                }
            }
        }
        if(num_sb > 1)
            Plot_Distorted_Grid(pCanvas, xsb, ysb, sgrid.nb, FS);
    }

    //  plot distorted scan field grid

    if( num_sb == 1
       && IcsData.PlotType != "Axial"
       && IcsData.PlotType != "Specified Position" )
            Plot_Distorted_Grid(pCanvas, xg, yg, sgrid.ng, FS);

    delete[] xspot;
    delete[] yspot;
    delete[] xg;
    delete[] yg;
    delete[] xsb;
    delete[] ysb;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Compute_Spot_Shape
 (double xspot[], double yspot[], double dvv, int nc, int ksb)
{
    int    i;
    Complex ai, aic, ai2, aic2, ai2aic;
    Complex ab_sp, ab_co, ab_as, ab_fc, ab_ch, ab_total;

    //  initialize xspot[], yspot[], xsb[] and ysb[]

    for(i=1; i <= num_dot; ++i) xspot[i] = yspot[i] = 0.0;

    // loop for each beam half angle

    for (i = 1; i <= num_dot; ++i)
    {
        ai     = si[i];
        aic    = conj(si[i]);
        ai2    = ai*ai;
        aic2   = aic*aic;
        ai2aic = ai2*aic;

        ab_sp = ap[nc].wsp * ai2aic;
        ab_co = ap[nc].wco1[ksb]*ai2
               +ap[nc].wco2[ksb]*ai*aic
               +ap[nc].wco3[ksb]*aic2;

        ab_as = ap[nc].was[ksb]*aic;
        ab_fc = ap[nc].wfc[ksb]*ai;

        ab_ch = (ap[nc].wch1*ai + ap[nc].wch2[ksb])*dvv;

        ab_total = ab_sp + ab_co + ab_as + ab_fc + ab_ch + ap[nc].wdi[ksb];

        xspot[i] = real(ab_total);
        yspot[i] = imag(ab_total);
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Plot_Each_Spot
    (TCanvas *pCanvas, double xspot[], double yspot[],
     int nc, int ksb, int FS)
{
    int    i, j, k, ia, ib;

    for (i = 1; i <= num_dot; ++i)
    {
        xspot[i] = sgrid.xg[nc] + sgrid.xb[ksb] + xspot[i]*ab_scale;
        yspot[i] = sgrid.yg[nc] + sgrid.yb[ksb] - yspot[i]*ab_scale;
    }

    ib = 1;
    for(j = 1; j <= IcsData.nring; ++j)
    {
        ia = ib + 1;
        ib = ia + IcsData.ndot*j - 1;

        GUIMove(pCanvas, xspot[ia], yspot[ia], FS);
        for(k=ia+1; k <= ib; ++k) GUIDraw(pCanvas, xspot[k], yspot[k], FS);
        GUIDraw(pCanvas, xspot[ia], yspot[ia], FS);
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Plot_Distorted_Grid
    (TCanvas *pCanvas, double xsb[], double ysb[], int ngb, int FS)
{
    int i, nstart, nend;

    GUIPen(pCanvas, clTeal, 1, FS);


    //  plot x lines

    for(i=1; i <= ngb; ++i)
    {
        nstart = (i-1)*ngb + 1;
        nend   = i * ngb;

        Plot_Grid_Line(pCanvas, xsb, ysb, nstart, nend, 1, FS);
    }

    //  plot y lines

    for(i=1; i <= ngb; ++i)
    {
        nstart = i;
        nend   = i + (ngb-1) * ngb;

        Plot_Grid_Line(pCanvas, xsb, ysb, nstart, nend, ngb, FS);
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Draw_Scale_Bar
    (TCanvas *pCanvas, int width, int height, int FS)
{
    static double xb_scale, xm_scale, xs_scale, xt_scale, sp_scale;
//    String g_scale, s_scale;
    String s_scale;
    char g_scale[40];
    int    x0;

    xb_scale = IcsData.xb;
    xm_scale = IcsData.xm;
    xs_scale = IcsData.xs;
    xt_scale = IcsData.xt;
    sp_scale = IcsData.scale;

    //  store current scale
    InputData[AI]->IcsData.scale     = IcsData.scale;


    x0 = (IcsData.PlotEffect == "Spot") ?
         (int)( 0.3*(double)width-0.5*grid_length ) :
         (int)( 0.3*((double)width - 0.7*(double)height) );

    GUIPen(pCanvas, clBlack, 1, FS);

    GUIMove(pCanvas, x0, height-10, FS);
    GUIDraw(pCanvas, x0+scale_length, height-10, FS);
    GUIMove(pCanvas, x0, height-10, FS);
    GUIDraw(pCanvas, x0, height-20, FS);
    GUIMove(pCanvas, x0+scale_length, height-10, FS);
    GUIDraw(pCanvas, x0+scale_length, height-20, FS);

    GUIFont(pCanvas, clBlack, 8, "Courier New", FS);

    if(IcsData.PlotEffect == "Spot")
    {
        if(  (IcsData.PlotType == "Axial"
           || IcsData.PlotType == "Specified Position")
           && num_sb > 1 )
        {
//            g_scale = "Grid Scale:        " + String(xb_scale*1.e3) + " (mm)";

            sprintf(g_scale, "Grid Scale: %8.4lf (um)", xb_scale*1.0e6);
//  HL 4/3/05
//            pCanvas->TextOut(x0+15,height-40, g_scale);
            GUIWrite(pCanvas,x0+15,height-45, g_scale, FS);
        }
        else
        {
            sprintf(g_scale, " ");


            if(IcsData.PlotType == "Main Field")
//                g_scale = "Grid Scale:        " + String(xm_scale*1.e3) + " (mm)";
                  sprintf(g_scale, "Grid Scale: %8.4lf (mm)", xm_scale*1.0e3);
            else if(IcsData.PlotType == "Sub Field")
//                g_scale = "Grid Scale:        " + String(xs_scale*1.e3) + " (mm)";
                  sprintf(g_scale, "Grid Scale: %8.4lf (mm)", xs_scale*1.0e3);
            else if(IcsData.PlotType == "Tertiary Field")
//                g_scale = "Grid Scale:        " + String(xt_scale*1.e3) + " (mm)";
                  sprintf(g_scale, "Grid Scale: %8.4lf (mm)", xt_scale*1.0e3);

//  HL 4/3/05
//            pCanvas->TextOut(x0+15,height-40, g_scale);
            GUIWrite(pCanvas,x0+15,height-45, g_scale, FS);
        }

        s_scale = "Aberration Scale:  "+String(sp_scale*1.e6) + " (um)";

//  HL 4/3/05
//        pCanvas->TextOut(x0+15,height-25, s_scale);
        GUIWrite(pCanvas,x0+15,height-30, s_scale, FS);
    }
    else if(IcsData.PlotEffect == "Current")
    {
        s_scale = "Scale:  "+String(sp_scale*1.e6) + " (um)";
//  HL 4/3/05
//        pCanvas->TextOut(x0+10,height-25, s_scale);
        GUIWrite(pCanvas,x0+15,height-30, s_scale, FS);
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Set_Required_Spot_Scale()
{
    int i, j, ksb, kch, nc, nx, ny;
    double *xspot, *yspot;
    double dvv;

    //  allocate memory for xspot[] and yspot[]

    xspot = new double[num_dot+1];
    yspot = new double[num_dot+1];

    //  set the number of spot grids in x and y

    if(   IcsData.PlotType == "Axial"
       || IcsData.PlotType == "Specified Position" )
    {
        nx = 1;
        ny = 1;
    }
    else
    {
        nx = IcsData.ngrid;
        ny = IcsData.ngrid;
    }

    //  allocate memory for ssize

    ssize = new SpotSize[num_spot+1];

    //  loops for each position inside scan field at the image

    nc = 0;
    for (i = 1; i <= nx; ++i)
    for (j = 1; j <= ny; ++j)
    {
        ++nc;

        //  allocate memory for ssize parameters

        ssize[nc].dx = new double[num_sb+1];
        ssize[nc].dy = new double[num_sb+1];

        //  loop for each shaped beam position

        for (ksb = 1; ksb <= num_sb; ++ksb)
        {
            //  loop for each energy spread

            dvv = -0.5*IcsData.dvv-IcsData.dvv_step;

            for (kch = 1; kch <= IcsData.nchro; ++kch)
            {
                dvv += IcsData.dvv_step;

                Compute_Spot_Shape(xspot, yspot, dvv, nc, ksb);

                Compute_Spot_Size(xspot, yspot, nc, kch, ksb);
            }
        }
    }

    if(IcsData.AutoScale == "On") Compute_Scale(nx, ny);

    delete[] xspot;
    delete[] yspot;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Compute_Spot_Size
 (double xspot[], double yspot[], int nc, int kch, int ksb)
{
    static double xmin, xmax, ymin, ymax;
    int i;

    if (kch == 1)
    {
        xmin = xmax = xspot[1];
        ymin = ymax = yspot[1];
    }

    for (i = 1; i <= num_dot; ++i)
    {
        if (xspot[i] < xmin)  xmin = xspot[i];
        if (xspot[i] > xmax)  xmax = xspot[i];
        if (yspot[i] < ymin)  ymin = yspot[i];
        if (yspot[i] > ymax)  ymax = yspot[i];
    }

    ssize[nc].dx[ksb] = xmax - xmin;
    ssize[nc].dy[ksb] = ymax - ymin;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Compute_Scale(int nx, int ny)

{
    int    nc, i, j, ksb;
    double dist_sq, dist_sq_max, blur_sq, blur_sq_max, ab_max;

    dist_sq_max = 0.0;
    blur_sq_max = 0.0;

    nc = 0;
    for (i = 1; i <= nx; ++i)
    for (j = 1; j <= ny; ++j)
    {
        ++nc;
        for(ksb=1; ksb <= num_sb; ++ksb)
        {
            dist_sq = abs(ap[nc].wdi[ksb]);
            blur_sq = sqrt( ssize[nc].dx[ksb]*ssize[nc].dx[ksb]
                           +ssize[nc].dy[ksb]*ssize[nc].dy[ksb] );

            if (dist_sq > dist_sq_max) dist_sq_max = dist_sq;
            if (blur_sq > blur_sq_max) blur_sq_max = blur_sq;
        }
    }

    ab_max = (blur_sq_max > dist_sq_max) ? blur_sq_max : dist_sq_max;

    if(   IcsData.PlotType == "Axial"
       || IcsData.PlotType == "Specified Position" )
        IcsData.scale = ab_max * (double)(IcsData.nsb);
    else
    {
//        if(IcsData.PlotType == "Main Field")
//            sf = (IcsData.xm > IcsData.ym) ? IcsData.xm : IcsData.ym;
//        else if(IcsData.PlotType == "Sub Field")
//            sf = (IcsData.xs > IcsData.ys) ? IcsData.xs : IcsData.ys;
//        else if(IcsData.PlotType == "Tertiary Field")
//            sf = (IcsData.xt > IcsData.yt) ? IcsData.xt : IcsData.yt;

        if(num_sb == 1)
            IcsData.scale = ab_max * (double)(IcsData.ngrid);
        else
        {
//            sb = (IcsData.xb > IcsData.yb) ? IcsData.xb : IcsData.yb;
            IcsData.scale = ab_max * (double)(IcsData.ngrid) * (double)(IcsData.nsb);
        }
    }

    Round_Scale(&IcsData.scale);
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Round_Scale(double *scale)
{
    double c, factor;
    double test[] = { 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0,
                      6.0, 7.0, 8.0, 9.0, 10.0 };

    int i=0;

    if (*scale == 0.0)  return;

    *scale = fabs(*scale);

    c = *scale;

    while (c > 10.0)  c /= 10.0;
    while (c <  1.0)  c *= 10.0;

    while (c > test[i+1]) ++i;

    factor = test[i]/c;

    *scale *= factor;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Write_Parameter_Table(TCanvas *pCanvas,
                                                int width, int height, int FS)
{
    char ms[50], ss[50], ts[50], mv[50], sv[50], tv[50], bs[50],
         al[50], dv[50], dd[50],dx[50], dy[50];
    int x0, y0;

    GUIFont(pCanvas, clBlack, 8, "Courier New", FS);

    sprintf(ms, "Main-field = (%6.2lf, %6.2lf) um", IcsData.xm*1.0e6, IcsData.ym*1.0e6);
    sprintf(ss, "Sub-field  = (%6.2lf, %6.2lf) um", IcsData.xs*1.0e6, IcsData.ys*1.0e6);
    sprintf(ts, "Tert-field = (%6.2lf, %6.2lf) um", IcsData.xt*1.0e6, IcsData.yt*1.0e6);

    sprintf(mv, "Main-field vector = (%6.2lf, %6.2lf) um", IcsData.xm*1.0e6, IcsData.ym*1.0e6);
    sprintf(sv, "Sub-field  vector = (%6.2lf, %6.2lf) um", IcsData.xs*1.0e6, IcsData.ys*1.0e6);
    sprintf(tv, "Tert-field vector = (%6.2lf, %6.2lf) um", IcsData.xt*1.0e6, IcsData.yt*1.0e6);

    if(IcsData.BeamShape == "Round")
        sprintf(bs, "Shaped beam      =  %6.2lf um", IcsData.xb*1.0e6);
    else
        sprintf(bs, "Shaped beam      = (%6.2lf, %6.2lf) um", IcsData.xb*1.0e6, IcsData.yb*1.0e6);

        sprintf(al, "Beam half angle  =  %6.2lf mrad", IcsData.alpha*1.0e3);

        sprintf(dv, "Energy spread    =  %6.2lf eV",   IcsData.dvv0);

        sprintf(dd, "Defocus distance =  %6.2lf um",   IcsData.dfd*1.0e6);

    x0 = (int) (0.55*(double)width);
    y0 = 50;

    if(IcsData.PlotType == "Axial")
    {
        if(num_sb > 1)
        {
            GUIWrite(pCanvas,x0, y0, bs, FS);
            y0 += 20;
        }

        GUIWrite(pCanvas,x0, y0, al, FS);
        y0 += 15;
        GUIWrite(pCanvas,x0, y0, dv, FS);
        y0 += 15;
        GUIWrite(pCanvas,x0, y0, dd, FS);
    }
    else
    {
        if(IcsData.PlotType == "Main Field")

          GUIWrite(pCanvas,x0, y0, ms, FS);

        else if(IcsData.PlotType == "Sub Field")
        {
            GUIWrite(pCanvas,x0, y0, mv, FS);
            y0 += 15;
            GUIWrite(pCanvas,x0, y0, ss, FS);
        }
        else if(IcsData.PlotType == "Tertiary Field")
        {
            GUIWrite(pCanvas,x0, y0, mv, FS);
            y0 += 15;
            GUIWrite(pCanvas,x0, y0, sv, FS);
            y0 += 15;
            GUIWrite(pCanvas,x0, y0, ts, FS);
        }
        else if(IcsData.PlotType == "Specified Position")
        {
            GUIWrite(pCanvas,x0, y0, mv, FS);
            y0 += 15;
            GUIWrite(pCanvas,x0, y0, sv, FS);
            y0 += 15;
            GUIWrite(pCanvas,x0, y0, tv, FS);
        }

        if(num_sb > 1)
        {
            y0 += 20;
            GUIWrite(pCanvas,x0, y0, bs, FS);
        }

        y0 += 20;
        GUIWrite(pCanvas,x0, y0, al, FS);
        y0 += 15;
        GUIWrite(pCanvas,x0, y0, dv, FS);
        y0 += 15;
        GUIWrite(pCanvas,x0, y0, dd, FS);
    }

    if(IcsData.PlotEffect == "Current")
    {
        sprintf(dx, "Beam Shift:  dx =  %8.4lf um",
            contour.xc*1.0e6);
        sprintf(dy, "             dy =  %8.4lf um",
            contour.yc*1.0e6);

        GUIWrite(pCanvas,x0+60, height-60, dx, FS);
        GUIWrite(pCanvas,x0+60, height-45, dy, FS);
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Write_Spot_Parameters ()
{
  int    icol, i, ix, iy, j, ksb, nc, nx, ny;
  double dist_sq, dist_sq_max, blur_sq, blur_sq_max;
  int    i_dist, j_dist, i_blur, j_blur, ksb_dist, ksb_blur;

  fprintf( InputData[AI]->spo_file, "==============================================================================\n");
  fprintf( InputData[AI]->spo_file, "\n");
  fprintf( InputData[AI]->spo_file, "\n");
  fprintf( InputData[AI]->spo_file, "                       DATA AND RESULTS FILES\n");
  fprintf( InputData[AI]->spo_file, "\n");
  fprintf( InputData[AI]->spo_file, "\n");
  fprintf( InputData[AI]->spo_file, "INPUT FILES:     Computed aberrations Data............     ");
  fprintf( InputData[AI]->spo_file, "%s\n", InputData[AI]->OutputResName.c_str());
  fprintf( InputData[AI]->spo_file, "\n");
  fprintf( InputData[AI]->spo_file, "OUTPUT FILES:    Spot Results (Blurs and Distortions).     ");
  fprintf( InputData[AI]->spo_file, "%s\n", InputData[AI]->OutputSpoName.c_str());
  fprintf( InputData[AI]->spo_file, "\n");
  fprintf( InputData[AI]->spo_file, "\n");
  fprintf( InputData[AI]->spo_file, "==============================================================================\n");

  // write out imaging conditions

  fprintf( InputData[AI]->spo_file, "\n\n");

  icol = 34 - InputData[AI]->focus.title.Length()/2;

  for (i = 1; i <= icol; ++i) fprintf( InputData[AI]->spo_file, " ");

  fprintf( InputData[AI]->spo_file, "%s", InputData[AI]->focus.title.c_str());

  fprintf( InputData[AI]->spo_file, "\n\n");
  fprintf( InputData[AI]->spo_file, "==============================================================================\n");

  fprintf( InputData[AI]->spo_file, "\n\n");
  fprintf( InputData[AI]->spo_file, "                       IMAGING CONDITIONS DATA\n\n");

  if (IcsData.PlotType == "Axial")
    fprintf( InputData[AI]->spo_file, "  Plotting Type :         Axial Spot Diagram");

  if (IcsData.PlotType == "Main Field")
    fprintf( InputData[AI]->spo_file, "  Plotting Type :         Main-Field Spot Diagram");

  if (IcsData.PlotType == "Sub Field")
    fprintf( InputData[AI]->spo_file, "  Plotting Type :         Sub-Field Spot Diagram");

  if (IcsData.PlotType == "Tertiary Field")
    fprintf( InputData[AI]->spo_file, "  Plotting Type :         Tertiary-Field Spot Diagram");

  if (IcsData.PlotType == "Specified Position")
    fprintf( InputData[AI]->spo_file, "  Plotting Type :         Specified-Position Spot Diagram");


  fprintf( InputData[AI]->spo_file, "\n");
  fprintf( InputData[AI]->spo_file, "\n  Beam Half Angle at Image Plane....... Alpha = %12.4lf mrad\n", 1.0e3*IcsData.alpha);

  if (IcsData.xb != 0.0)
  {
    if(IcsData.BeamShape == "Square")
    fprintf( InputData[AI]->spo_file, "\n  Beam Size at Image Plane ........... Xb, Yb = %12.4lf %12.4lf micron\n", 1.0e6*IcsData.xb, 1.0e6*IcsData.yb);
    else
    fprintf( InputData[AI]->spo_file, "\n  Beam Diameter at Image Plane ........... Db = %12.4lf micron\n", 1.0e6*IcsData.xb);
  }

  fprintf( InputData[AI]->spo_file, "\n");

  if (IcsData.PlotType == "Main Field")
    fprintf( InputData[AI]->spo_file, "\n  Main Field ......................... Xm, Ym = %12.4lf %12.4lf micron\n", 1.0e6*IcsData.xm, 1.0e6*IcsData.ym);

  if (IcsData.PlotType == "Sub Field")
  {
    fprintf( InputData[AI]->spo_file, "\n  Main-Field Vector .................. Xm, Ym = %12.4lf %12.4lf micron\n", 1.0e6*IcsData.xm, 1.0e6*IcsData.ym);

    fprintf( InputData[AI]->spo_file, "\n  Sub Field .......................... Xs, Ys = %12.4lf %12.4lf micron\n", 1.0e6*IcsData.xs, 1.0e6*IcsData.ys);
  }

  if (IcsData.PlotType == "Tertiary Field")
  {
    fprintf( InputData[AI]->spo_file, "\n  Main-Field Vector .................. Xm, Ym = %12.4lf %12.4lf micron\n", 1.0e6*IcsData.xm, 1.0e6*IcsData.ym);

    fprintf( InputData[AI]->spo_file, "\n  Sub-Field Vector ................... Xs, Ys = %12.4lf %12.4lf micron\n", 1.0e6*IcsData.xs, 1.0e6*IcsData.ys);

    fprintf( InputData[AI]->spo_file, "\n  Tertiary Field ..................... Xt, Yt = %12.4lf %12.4lf micron\n", 1.0e6*IcsData.xt, 1.0e6*IcsData.yt);
  }

  if (IcsData.PlotType == "Specified Position")
  {
    fprintf( InputData[AI]->spo_file, "\n  Main-Field Vector .................. Xm, Ym = %12.4lf %12.4lf micron\n", 1.0e6*IcsData.xm, 1.0e6*IcsData.ym);

    fprintf( InputData[AI]->spo_file, "\n  Sub-Field Vector ................... Xs, Ys = %12.4lf %12.4lf micron\n", 1.0e6*IcsData.xs, 1.0e6*IcsData.ys);

    fprintf( InputData[AI]->spo_file, "\n  Tertiary-Field Vector .............. Xt, Yt = %12.4lf %12.4lf micron\n", 1.0e6*IcsData.xt, 1.0e6*IcsData.yt);
  }

    fprintf( InputData[AI]->spo_file, "\n  Energy Spread .......................... dV = %14.6lf eV\n", IcsData.dvv0);
    fprintf( InputData[AI]->spo_file, "\n  Defocus Distanse ...................... DFD = %12.4lf micron\n", 1.0e6*IcsData.dfd);



  //  set the number of spot grids in x and y

  if(   IcsData.PlotType == "Axial"
     || IcsData.PlotType == "Specified Position" )
  {
      nx = 1;
      ny = 1;
  }
  else
  {
      nx = IcsData.ngrid;
      ny = IcsData.ngrid;
  }

  //  find max distortion and blur

  dist_sq_max = 0.0;
  blur_sq_max = 0.0;

  i_dist = j_dist = ksb_dist = 1;
  i_blur = j_blur = ksb_blur = 1;

  nc = 0;
  for (j = 1; j <= ny; ++j)
  for (i = 1; i <= nx; ++i)
  {
    ++nc;
    for(ksb=1; ksb <= num_sb; ++ksb)
    {
     dist_sq = abs(ap[nc].spot_centre[ksb]) * abs(ap[nc].spot_centre[ksb]);

     blur_sq = ssize[nc].dx[ksb] * ssize[nc].dx[ksb]
              +ssize[nc].dy[ksb] * ssize[nc].dy[ksb];

     if(dist_sq > dist_sq_max)
     {
      dist_sq_max = dist_sq;
      i_dist      = i;
      j_dist      = j;
      ksb_dist    = ksb;
     }

     if(blur_sq > blur_sq_max)
     {
      blur_sq_max = blur_sq;
      i_blur      = i;
      j_blur      = j;
      ksb_blur    = ksb;
     }
    }
  }

  //  write out x, y distortion and blur for each location

  fprintf( InputData[AI]->spo_file, "\n");
  fprintf( InputData[AI]->spo_file, "\n");
  fprintf( InputData[AI]->spo_file, "==============================================================================\n\n\n");

  if(IcsData.PlotType == "Axial")
  {

      if(num_sb == 1)
      {
       fprintf( InputData[AI]->spo_file, "              x-blur ........... (microns) =%12.5f\n", ssize[1].dx[1]*1.e6);
       fprintf( InputData[AI]->spo_file, "              y-blur ........... (microns) =%12.5f\n", ssize[1].dy[1]*1.e6);

       fprintf( InputData[AI]->spo_file, "              x-dist ........... (microns) =%12.5f\n", real(ap[1].spot_centre[1])*1.0e6);
       fprintf( InputData[AI]->spo_file, "              y-dist ........... (microns) =%12.5f\n", imag(ap[1].spot_centre[1])*1.0e6);
      }
      else
      {
       fprintf( InputData[AI]->spo_file, " Shaped Beam (mm)   Distortion (microns)     Blur (microns)\n");
       fprintf( InputData[AI]->spo_file, "\n");
       fprintf( InputData[AI]->spo_file, "  x-beam  y-beam      x-dist    y-dist      x-blur    y-blur\n\n");

       for(ksb=1; ksb <= num_sb; ++ksb)
        fprintf( InputData[AI]->spo_file, "%8.3f%8.3f  %10.5f%10.5f  %10.5f%10.5f\n",
                 real(wbi[ksb])*1.0e3,
                 imag(wbi[ksb])*1.0e3,
                 real(ap[1].spot_centre[ksb])*1.0e6,
                 imag(ap[1].spot_centre[ksb])*1.0e6,
                 ssize[1].dx[ksb]*1.0e6,
                 ssize[1].dy[ksb]*1.0e6 );
      }
  }
  else if(IcsData.PlotType == "Main Field")
  {

      if(num_sb == 1)
      {
       fprintf( InputData[AI]->spo_file, " Main Field Coords (mm)   Distortion (microns)       Blur (microns)\n");
       fprintf( InputData[AI]->spo_file, "\n");
       fprintf( InputData[AI]->spo_file, "    x-main    y-main        x-dist    y-dist        x-blur    y-blur\n");
      }
      else
      {
       fprintf( InputData[AI]->spo_file, " Field Coords (mm)  Shaped Beam (mm)     Distortion (um)          Blur (um)\n");
       fprintf( InputData[AI]->spo_file, "\n");
       fprintf( InputData[AI]->spo_file, "  x-main  y-main     x-beam  y-beam     x-dist     y-dist     x-blur    y-blur\n");
      }

      nc = 0;
      for (j = 1; j <= ny; ++j)
      {
        if(num_sb == 1)  fprintf( InputData[AI]->spo_file, "\n");

        for (i = 1; i <= nx; ++i)
        {
         if(num_sb > 1) fprintf( InputData[AI]->spo_file, "\n");

          ++nc;
          if(num_sb == 1)
           fprintf( InputData[AI]->spo_file, "%10.3f%10.3f    %10.3f%10.3f    %10.3f%10.3f\n",
                    xdef[i]*1.0e3,
                    ydef[j]*1.0e3,
                    real(ap[nc].spot_centre[1])*1.0e6,
                    imag(ap[nc].spot_centre[1])*1.0e6,
                    ssize[nc].dx[1]*1.0e6,
                    ssize[nc].dy[1]*1.0e6 );
          else
           for(ksb=1; ksb <= num_sb; ++ksb)
            fprintf( InputData[AI]->spo_file, "%8.3f%8.3f   %8.3f%8.3f%11.5f%11.5f %10.5f%10.5f\n",
                     xdef[i]*1.0e3,
                     ydef[j]*1.0e3,
                     real(wbi[ksb])*1.0e3,
                     imag(wbi[ksb])*1.0e3,
                     real(ap[nc].spot_centre[ksb])*1.0e6,
                     imag(ap[nc].spot_centre[ksb])*1.0e6,
                     ssize[nc].dx[ksb]*1.0e6,
                     ssize[nc].dy[ksb]*1.0e6 );
        }
      }

      fprintf( InputData[AI]->spo_file, "\n");
      fprintf( InputData[AI]->spo_file, "\n");

      if(num_sb == 1)
      {
       fprintf( InputData[AI]->spo_file, "Max distortion = %10.3f microns     at     xmain = %10.3f mm\n",
                          sqrt(dist_sq_max)*1.0e6, xdef[i_dist]*1.0e3 );
       fprintf( InputData[AI]->spo_file, "                                               ymain = %10.3f mm\n",
                          ydef[j_dist]*1.0e3 );
       fprintf( InputData[AI]->spo_file, "\n");

       fprintf( InputData[AI]->spo_file, "Max blur ..... = %10.3f microns     at     xmain = %10.3f mm\n",
                          sqrt(blur_sq_max)*1.0e6, xdef[i_blur]*1.0e3 );
       fprintf( InputData[AI]->spo_file, "                                               ymain = %10.3f mm\n",
                          ydef[j_blur]*1.0e3 );
      }
      else
      {
       fprintf( InputData[AI]->spo_file, "Max distortion = %10.3f microns     at     x-main = %10.3f mm\n",
                sqrt(dist_sq_max)*1.0e6, xdef[i_dist]*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               y-main = %10.3f mm\n",
                ydef[j_dist]*1.e3);
       fprintf( InputData[AI]->spo_file, "                                               x-beam = %10.3f mm\n",
                real(wbi[ksb_dist])*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               y-beam = %10.3f mm\n",
                imag(wbi[ksb_dist])*1.0e3);
       fprintf( InputData[AI]->spo_file, "\n");

       fprintf( InputData[AI]->spo_file, "Max blur ..... = %10.3f microns     at     x-main = %10.3f mm\n",
                sqrt(blur_sq_max)*1.0e6, xdef[i_blur]*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               y-main = %10.3f mm\n",
                ydef[j_blur]*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               x-beam = %10.3f mm\n",
                real(wbi[ksb_blur])*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               y-beam = %10.3f mm\n",
                imag(wbi[ksb_blur])*1.0e3);
      }
  }
  else if(IcsData.PlotType == "Sub Field")
  {
      fprintf( InputData[AI]->spo_file, "              Main field x-coordinate (mm) =%10.3f\n", IcsData.xm*1.e3);
      fprintf( InputData[AI]->spo_file, "              Main field y-coordinate (mm) =%10.3f\n", IcsData.ym*1.e3);
      fprintf( InputData[AI]->spo_file, "\n");
      fprintf( InputData[AI]->spo_file, "\n");

      if(num_sb == 1)
      {
       fprintf( InputData[AI]->spo_file, "  Sub Field Coords (mm)   Distortion (microns)       Blur (microns)\n");
       fprintf( InputData[AI]->spo_file, "\n");
       fprintf( InputData[AI]->spo_file, "     x-sub     y-sub        x-dist    y-dist        x-blur    y-blur\n");
      }
      else
      {
       fprintf( InputData[AI]->spo_file, " Field Coords (mm)  Shaped Beam (mm)     Distortion (um)          Blur (um)\n");
       fprintf( InputData[AI]->spo_file, "\n");
       fprintf( InputData[AI]->spo_file, "   x-sub   y-sub     x-beam  y-beam     x-dist     y-dist     x-blur    y-blur\n");
      }

      nc = 0;
      for (j = 1; j <= ny; ++j)
      {
        if(num_sb == 1)  fprintf( InputData[AI]->spo_file, "\n");

        for (i = 1; i <= nx; ++i)
        {
          if(num_sb > 1) fprintf( InputData[AI]->spo_file, "\n");

          ++nc;

          if(num_sb == 1)
           fprintf( InputData[AI]->spo_file, "%10.3f%10.3f    %10.3f%10.3f    %10.3f%10.3f\n",
                    xdef[i]*1.0e3,
                    ydef[j]*1.0e3,
                    real(ap[nc].spot_centre[1])*1.0e6,
                    imag(ap[nc].spot_centre[1])*1.0e6,
                    ssize[nc].dx[1]*1.0e6,
                    ssize[nc].dy[1]*1.0e6 );
          else
           for(ksb=1; ksb <= num_sb; ++ksb)
            fprintf( InputData[AI]->spo_file, "%8.3f%8.3f   %8.3f%8.3f%11.5f%11.5f %10.5f%10.5f\n",
                    xdef[i]*1.0e3,
                    ydef[j]*1.0e3,
                    real(wbi[ksb])*1.0e3,
                    imag(wbi[ksb])*1.0e3,
                    real(ap[nc].spot_centre[ksb])*1.0e6,
                    imag(ap[nc].spot_centre[ksb])*1.0e6,
                    ssize[nc].dx[ksb]*1.0e6,
                    ssize[nc].dy[ksb]*1.0e6 );
        }
      }

      fprintf( InputData[AI]->spo_file, "\n");
      fprintf( InputData[AI]->spo_file, "\n");

      if(num_sb == 1)
      {
       fprintf( InputData[AI]->spo_file, "Max distortion = %10.3f microns     at      xsub = %10.3f mm\n",
                          sqrt(dist_sq_max)*1.e6, xdef[i_dist]*1.e3 );
       fprintf( InputData[AI]->spo_file, "                                                ysub = %10.3f mm\n",
                          ydef[j_dist]*1.e3 );
       fprintf( InputData[AI]->spo_file, "\n");

       fprintf( InputData[AI]->spo_file, "Max blur ..... = %10.3f microns     at      xsub = %10.3f mm\n",
                          sqrt(blur_sq_max)*1.e6, xdef[i_blur]*1.e3 );
       fprintf( InputData[AI]->spo_file, "                                                ysub = %10.3f mm\n",
                          ydef[j_blur]*1.e3 );
      }
      else
      {
       fprintf( InputData[AI]->spo_file, "Max distortion = %10.3f microns     at     x-sub  = %10.3f mm\n",
                sqrt(dist_sq_max)*1.0e6, xdef[i_dist]*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               y-sub  = %10.3f mm\n",
                ydef[j_dist]*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               x-beam = %10.3f mm\n",
                real(wbi[ksb_dist])*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               y-beam = %10.3f mm\n",
                imag(wbi[ksb_dist])*1.0e3);
       fprintf( InputData[AI]->spo_file, "\n");

       fprintf( InputData[AI]->spo_file, "Max blur ..... = %10.3f microns     at     x-sub  = %10.3f mm\n",
                sqrt(blur_sq_max)*1.e6, xdef[i_blur]*1.e3);
       fprintf( InputData[AI]->spo_file, "                                               y-sub  = %10.3f mm\n",
                ydef[j_blur]*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               x-beam = %10.3f mm\n",
                real(wbi[ksb_blur])*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               y-beam = %10.3f mm\n",
                imag(wbi[ksb_blur])*1.0e3);
     }
  }
  else if(IcsData.PlotType == "Tertiary Field")
  {
      fprintf( InputData[AI]->spo_file, "              Main field x-coordinate (mm) =%10.3f\n", IcsData.xm*1.e3);
      fprintf( InputData[AI]->spo_file, "              Main field y-coordinate (mm) =%10.3f\n", IcsData.ym*1.e3);
      fprintf( InputData[AI]->spo_file, "              Sub  field x-coordinate (mm) =%10.3f\n", IcsData.xs*1.e3);
      fprintf( InputData[AI]->spo_file, "              Sub  field y-coordinate (mm) =%10.3f\n", IcsData.ys*1.e3);
      fprintf( InputData[AI]->spo_file, "\n");
      fprintf( InputData[AI]->spo_file, "\n");

      if(num_sb == 1)
      {
       fprintf( InputData[AI]->spo_file, "  Tert Field Coords (mm)  Distortion (microns)       Blur (microns)\n");
       fprintf( InputData[AI]->spo_file, "\n");
       fprintf( InputData[AI]->spo_file, "    x-tert    y-tert        x-dist    y-dist        x-blur    y-blur\n");
      }
      else
      {
       fprintf( InputData[AI]->spo_file, " Field Coords (mm)  Shaped Beam (mm)     Distortion (um)          Blur (um)\n");
       fprintf( InputData[AI]->spo_file, "\n");
       fprintf( InputData[AI]->spo_file, "  x-tert  y-tert     x-beam  y-beam     x-dist     y-dist     x-blur    y-blur\n");
      }

      nc = 0;
      for (j = 1; j <= ny; ++j)
      {
        if(num_sb == 1)  fprintf( InputData[AI]->spo_file, "\n");

        for (i = 1; i <= nx; ++i)
        {
          if(num_sb > 1) fprintf( InputData[AI]->spo_file, "\n");

          ++nc;

          if(num_sb == 1)
           fprintf( InputData[AI]->spo_file, "%10.3f%10.3f    %10.3f%10.3f    %10.3f%10.3f\n",
                    xdef[i]*1.0e3,
                    ydef[j]*1.0e3,
                    real(ap[nc].spot_centre[1])*1.0e6,
                    imag(ap[nc].spot_centre[1])*1.0e6,
                    ssize[nc].dx[1]*1.0e6,
                    ssize[nc].dy[1]*1.0e6 );
          else
           for(ksb=1; ksb <= num_sb; ++ksb)
            fprintf( InputData[AI]->spo_file, "%8.3f%8.3f   %8.3f%8.3f%11.5f%11.5f %10.5f%10.5f\n",
                    xdef[i]*1.0e3,
                    ydef[j]*1.0e3,
                    real(wbi[ksb])*1.0e3,
                    imag(wbi[ksb])*1.0e3,
                    real(ap[nc].spot_centre[ksb])*1.0e6,
                    imag(ap[nc].spot_centre[ksb])*1.0e6,
                    ssize[nc].dx[ksb]*1.0e6,
                    ssize[nc].dy[ksb]*1.0e6 );
        }
      }

      fprintf( InputData[AI]->spo_file, "\n");
      fprintf( InputData[AI]->spo_file, "\n");

      if(num_sb == 1)
      {
       fprintf( InputData[AI]->spo_file, "Max distortion = %10.3f microns     at      xsub = %10.3f mm\n",
                          sqrt(dist_sq_max)*1.e6, xdef[i_dist]*1.e3 );
       fprintf( InputData[AI]->spo_file, "                                                ysub = %10.3f mm\n",
                          ydef[j_dist]*1.e3 );
       fprintf( InputData[AI]->spo_file, "\n");

       fprintf( InputData[AI]->spo_file, "Max blur ..... = %10.3f microns     at      xsub = %10.3f mm\n",
                          sqrt(blur_sq_max)*1.e6, xdef[i_blur]*1.e3 );
       fprintf( InputData[AI]->spo_file, "                                                ysub = %10.3f mm\n",
                          ydef[j_blur]*1.e3 );
      }
      else
      {
       fprintf( InputData[AI]->spo_file, "Max distortion = %10.3f microns     at     x-sub  = %10.3f mm\n",
                sqrt(dist_sq_max)*1.0e6, xdef[i_dist]*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               y-sub  = %10.3f mm\n",
                ydef[j_dist]*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               x-beam = %10.3f mm\n",
                real(wbi[ksb_dist])*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               y-beam = %10.3f mm\n",
                imag(wbi[ksb_dist])*1.0e3);
       fprintf( InputData[AI]->spo_file, "\n");

       fprintf( InputData[AI]->spo_file, "Max blur ..... = %10.3f microns     at     x-sub  = %10.3f mm\n",
                sqrt(blur_sq_max)*1.e6, xdef[i_blur]*1.e3);
       fprintf( InputData[AI]->spo_file, "                                               y-sub  = %10.3f mm\n",
                ydef[j_blur]*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               x-beam = %10.3f mm\n",
                real(wbi[ksb_blur])*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               y-beam = %10.3f mm\n",
                imag(wbi[ksb_blur])*1.0e3);
     }
  }
  else if(IcsData.PlotType == "Specified Position")
  {
      fprintf( InputData[AI]->spo_file, "      Specified position in x direction ........... xm (mm) =%10.3f\n",   IcsData.xm*1.0e3);
      fprintf( InputData[AI]->spo_file, "                                                    xs (mm) =%10.3f\n",   IcsData.xs*1.0e3);
      fprintf( InputData[AI]->spo_file, "                                                    xt (mm) =%10.3f\n",   IcsData.xt*1.0e3);
      fprintf( InputData[AI]->spo_file, "      Specified position in y direction ........... ym (mm) =%10.3f\n",   IcsData.ym*1.0e3);
      fprintf( InputData[AI]->spo_file, "                                                    ys (mm) =%10.3f\n",   IcsData.ys*1.0e3);
      fprintf( InputData[AI]->spo_file, "                                                    yt (mm) =%10.3f\n\n", IcsData.yt*1.0e3);

      if(num_sb == 1)
      {
       fprintf( InputData[AI]->spo_file, "              x-blur ........... (microns) =%10.3f\n", ssize[1].dx[1]*1.0e6);
       fprintf( InputData[AI]->spo_file, "              y-blur ........... (microns) =%10.3f\n", ssize[1].dy[1]*1.0e6);
       fprintf( InputData[AI]->spo_file, "              x-distortion ..... (microns) =%10.3f\n", real(ap[1].spot_centre[1])*1.0e6);
       fprintf( InputData[AI]->spo_file, "              y-distortion ..... (microns) =%10.3f\n", imag(ap[1].spot_centre[1])*1.0e6);
      }
      else
      {
       fprintf( InputData[AI]->spo_file, " Shaped Beam (mm)     Distortion (um)          Blur (um)\n");
       fprintf( InputData[AI]->spo_file, "\n");
       fprintf( InputData[AI]->spo_file, "  x-beam  y-beam     x-dist     y-dist      x-blur    y-blur\n\n");

       for(ksb=1; ksb <= num_sb; ++ksb)
        fprintf( InputData[AI]->spo_file, "%8.3f%8.3f  %10.5f%10.5f  %10.5f%10.5f\n",
                 real(wbi[ksb])*1.0e3,
                 imag(wbi[ksb])*1.0e3,
                 real(ap[1].spot_centre[ksb])*1.0e6,
                 imag(ap[1].spot_centre[ksb])*1.0e6,
                 ssize[nc].dx[ksb]*1.0e6,
                 ssize[nc].dy[ksb]*1.0e6 );

       fprintf( InputData[AI]->spo_file, "\n");
       fprintf( InputData[AI]->spo_file, "\n");

       fprintf( InputData[AI]->spo_file, "Max distortion = %10.3f microns     at     x-beam = %10.3f mm\n",
                sqrt(dist_sq_max)*1.e6, real(wbi[ksb_dist])*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               y-beam = %10.3f mm\n",
                imag(wbi[ksb_dist])*1.0e3);
       fprintf( InputData[AI]->spo_file, "\n");

       fprintf( InputData[AI]->spo_file, "Max blur ..... = %10.3f microns     at     x-beam = %10.3f mm\n",
                sqrt(blur_sq_max)*1.e6, real(wbi[ksb_blur])*1.0e3);
       fprintf( InputData[AI]->spo_file, "                                               y-beam = %10.3f mm\n",
                imag(wbi[ksb_blur])*1.0e3);
      }
  }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Plot_Current_Density_Contour(TImage* Image1, int kc, int FS)
{
    contour.x  = new double[IcsData.kbinm +1];
    contour.y  = new double[IcsData.kbinm +1];

    hist.cont  = new double[IcsData.kbinm+1];
    hist.xcont = new double[IcsData.kbin +1];
    hist.ycont = new double[IcsData.kbin +1];
    hist.xcoor = new double[IcsData.kbin +2];
    hist.ycoor = new double[IcsData.kbin +2];

    hist.dcont = new double[IcsData.kbinm+1];
    hist.dz    = new double[IcsData.kbinm+1];
    hist.dr    = new double[IcsData.kbinm+1];


    //  Reset IcsData.nsb to 3 for plotting current contour
    IcsData.nsb = 3;

    Set_Ray_Positions();

    Set_Ray_Slopes();

    Compute_3rd_Order_AP();

    if(IcsData.AutoScale == "On") Set_Required_Contour_Scale();

    Plot_Contour_and_Histogram(Image1, kc, FS);

    delete[] contour.x;
    delete[] contour.y;

    delete[] hist.cont;
    delete[] hist.xcont;
    delete[] hist.ycont;
    delete[] hist.xcoor;
    delete[] hist.ycoor;

    delete[] hist.dcont;
    delete[] hist.dz;
    delete[] hist.dr;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Set_Required_Contour_Scale()
{
    int    i, k, kch, ksb;
    double pi4, theta, xal, yal, xp, yp, d, dx, dy, dmax, dvv;
    double xpos[9], ypos[9];
    Complex sai;

    pi4 = atan(1.0);

    //  find the centre coordinates (xc, yc)
    //  complex beam half angle = W0
    //  energy spread = 0
    //  ref. (ksb) of origin of shaped beam = 5

    ksb = (num_sb == 1) ? 1 : 5;
    Compute_AB_Vector(&xp, &yp, W0, 0.0, ksb);

    contour.xc = xp;
    contour.yc = yp;

    // loop for four corners of beam and calculate the ray positions

    k   = 0;
    for (i = 1; i <= 4; ++i)
    {
        theta = pi4 * (double)(2*i-1);
        xal   = IcsData.alpha * cos(theta);
        yal   = IcsData.alpha * sin(theta);
        sai    = Complex(xal, yal);

        if(num_sb == 1) ksb = 1;
        else
        {
            if(i == 1)      ksb = 9;
            else if(i == 2) ksb = 7;
            else if(i == 3) ksb = 1;
            else if(i == 4) ksb = 3;
        }

        dvv = -0.5*IcsData.dvv;

        for (kch = 1; kch <= 2; ++kch)
        {
            Compute_AB_Vector(&xp, &yp, sai, dvv, ksb);

            xpos[++k] = xp;
            ypos[  k] = yp;

            dvv += IcsData.dvv;
        }
    }

    // find the maximum distance dmax between corner points and centre point

    dmax = 0.0;

    for (i = 1; i <= 8; ++i)
    {
        dx = xpos[i] - contour.xc;
        dy = ypos[i] - contour.yc;
        d  = 2.0 * sqrt (dx*dx + dy*dy);
        if (dmax < d) dmax = d;
    }

    // set scale

    IcsData.scale = (num_sb == IcsData.nsb) ?
                    Normalise_Value(1.5*dmax) : Normalise_Value (1.2*dmax);
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Compute_AB_Vector(double *xspot, double *yspot, Complex sai, double dvv, int ksb)
{
    Complex ai, aic, ai2, aic2, ai2aic;
    Complex ab_sp, ab_co, ab_as, ab_fc, ab_ch, ab_total;

    ai     = sai;
    aic    = conj(sai);
    ai2    = ai*ai;
    aic2   = aic*aic;
    ai2aic = ai2*aic;

    ab_sp = ap[1].wsp * ai2aic;
    ab_co = ap[1].wco1[ksb]*ai2
           +ap[1].wco2[ksb]*ai*aic
           +ap[1].wco3[ksb]*aic2;

    ab_as = ap[1].was[ksb]*aic;
    ab_fc = ap[1].wfc[ksb]*ai;

    ab_ch = (ap[1].wch1*ai + ap[1].wch2[ksb])*dvv;

    ab_total = ab_sp + ab_co + ab_as + ab_fc + ab_ch + ap[1].wdi[ksb];

    *xspot = real(ab_total + wbi[ksb]);
    *yspot = imag(ab_total + wbi[ksb]);
}
//---------------------------------------------------------------------------
double __fastcall TIcsForm::Normalise_Value(double x)
{
    int   nx;
    double s = 1.0, sx;

    do
    {
        if (x < 1.0)
        {
            x *= 10.0;
            s /= 10.0;
        }
        if (x > 10.0)
        {
            x /= 10.0;
            s *= 10.0;
        }
    }
    while (x < 1.0 || x > 10.0);

    nx = (int)(x+0.5);
    sx = (double)(nx)*s;

    return sx;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Plot_Contour_and_Histogram(TImage* Image1, int kc, int FS)
{
    int    width, height;
    String caption, title;

    TCanvas *pCanvas = Image1->Canvas;

    width = Image1->Width;
    height= Image1->Height;

    //  set spot grid and scale bar length

    grid_length = (width < height) ? 0.35*(double)width : 0.35*(double)height;
    scale_length = grid_length;

    //  clear canvas

    TRect NewRect = Rect(0, 0, width, height);
    if(kc == 1)
        pCanvas->Brush->Color = clWhite;
    else
        pCanvas->Brush->Color = clBtnFace;

    pCanvas->FillRect(NewRect);


    Set_Histogram_Boxes();

    Set_Random_Number_Generators();

    Compute_and_Store_Current_Density();

    //  set and plot the plot box

    Set_Plot_Box(Image1, box, 11, FS);

    Draw_Plot_Box (pCanvas,  box[0], 0, FS);
    Draw_Plot_Box (pCanvas,  box[1], 1, FS);
    Draw_Plot_Box (pCanvas,  box[2], 2, FS);
    Draw_Plot_Box (pCanvas,  box[3], 3, FS);

    Plot_Contour(pCanvas, box[2], FS);
    Plot_Histogram(pCanvas, box, FS);

    //  draw scale bar

    Draw_Scale_Bar(pCanvas, width, height, FS);

    //  write title

    Write_Box_Title(pCanvas, width, 4, title, FS);
    Write_Box_Title(pCanvas, width, 24, IcsData.PlotType, FS);

    Write_Parameter_Table(pCanvas, width, height, FS);

    if(kc == 1)
    {
        Image1->Visible = true;
        Image1->Enabled = true;
    }
    else
    {
        Image1->Visible = false;
        Image1->Enabled = false;
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Set_Histogram_Boxes()
{
    int   i, k, kbin1;
    double db5;

    // set xcont and ycont for x and y coordinates at the centre of each bin

    db5           = 0.5 * grid_length;
    contour.scale = grid_length/IcsData.scale;
    contour.ds    = grid_length/(double)IcsData.kbin;

    hist.xcont[1] = -db5 + 0.5*contour.ds;
    hist.ycont[1] =  db5 - 0.5*contour.ds;

    for (k = 2; k <= IcsData.kbin; ++k)
    {
        hist.xcont[k] = hist.xcont[k-1] + contour.ds;
        hist.ycont[k] = hist.ycont[k-1] - contour.ds;
    }

    // set xcoor and ycoor for x and y coordinates at left side of each bin

    hist.xcoor[1] = -db5;
    hist.ycoor[1] =  db5;
    kbin1 = IcsData.kbin + 1;
    for (k = 2; k <= kbin1; ++k)
    {
        hist.xcoor[k] = hist.xcoor[k-1] + contour.ds;
        hist.ycoor[k] = hist.ycoor[k-1] - contour.ds;
    }

    // initialise hist.cont to zero

    for (i = 1; i <= IcsData.kbinm; ++i) hist.cont[i] = 0.0;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Set_Random_Number_Generators()

//  set_random_number_generators for initialising 6 random number generators
//  each using 3 linear congruential pseudo-random sequences
//  data.nseed = a positive integer for initializing the generators

{
    static int   m1 = 259200,  j1 = 7141,  k1 = 54773;
    static int   m2 = 134456,  j2 = 8121,  k2 = 28411;
    static int   m3 = 243000,  j3 = 4561,  k3 = 51349;

    static double r1 = 3.8580247e-6;
    static double r2 = 7.4373773e-6;

    int l, i;

    // loop for each of the 6 generators

    for(l=1; l <= 6; ++l)
    {
        // initialize the 3 sequences

        random.i1[l] = (IcsData.nseed + l - 1 + k1) % m1;

        random.i1[l] = (random.i1[l] * j1 + k1) % m1;
        random.i2[l] = random.i1[l] % m2;

        random.i1[l] = (random.i1[l] * j1 + k1) % m1;
        random.i3[l] = random.i1[l] % m3;

        // generate 97 initial random numbers

        for (i = 1; i <= 97; ++i)
        {
            random.i1[l]   = (random.i1[l] * j1 + k1) % m1;
            random.i2[l]   = (random.i2[l] * j2 + k2) % m2;
            random.x[i][l] = ( (double)random.i1[l]
                            +  (double)random.i2[l] * r2 ) * r1;
        }
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Compute_and_Store_Current_Density()
{
    int    i, k, kray1, krayf;
    double x, y, xa, ya, xb, yb, xg, yg, dvv, xspot, yspot;
    Complex sai, wm, ws, wt;

    //  set main, sub, and tertiary field vecotrs

    if(IcsData.PlotType == "Axial")
        wm = ws = wt = 0.0;
    else if(IcsData.PlotType == "Specified Position")
    {
        wm = Complex(IcsData.xm, IcsData.ym);
        ws = Complex(IcsData.xs, IcsData.ys);
        wt = Complex(IcsData.xt, IcsData.yt);
    }

    //  set aberration polynomial only related to field vectors

    wbi[1] = W0;
    Set_Normal_AP(wm, ws, wt, 1, 1);


    //  loop for each particle

    kray1 = (int)(IcsData.kray/20);
    krayf = 5;
    for (k = 1; k <= IcsData.kray; ++k)
    {
        // generate an angle (xa, ya) with random number generator

        while (1)
        {
            x = 2.0*Random_Number(1) - 1.0;
            y = 2.0*Random_Number(2) - 1.0;
            if ((x*x+y*y) <= 1.0) break;
        }
        xa = x*IcsData.alpha;
        ya = y*IcsData.alpha;
        sai = Complex(xa, ya);

        // generate an off-axis distance (xb, yb) with random number generator

        if(num_sb == 1) wbi[1] = W0;
        else
        {
            if(IcsData.BeamShape == "Round")
            {
                Gauss_Radius (&xg, &yg);
                xb = 0.5 * xg * IcsData.xb;
                yb = 0.5 * yg * IcsData.xb;
                wbi[1] = Complex(xb, yb);
            }
            else
            {
                xb = 0.5*(2.0*Random_Number(3) - 1.0)*IcsData.xb;
                yb = 0.5*(2.0*Random_Number(4) - 1.0)*IcsData.yb;
                wbi[1] = Complex(xb, yb);
            }
        }

        // generate an energy spread dvv according to gaussian distribution
        // with random number generator

        if (IcsData.dvv == 0.0)  dvv = 0.0;
        else  dvv = 0.5*Get_Gauss(Random_Number(5))*IcsData.dvv;

        if(wbi[1] != W0) Add_Shaped_Beam_AP(wm, ws, wt, wbi[1]);

        // calculate aberration vector at image plane

        Compute_AB_Vector(&xspot, &yspot, sai, dvv, 1);

        // store xspot and yspot into array cont

        Store_Spot(xspot, yspot);

        if(wbi[1] != W0) Reset_Constant_AP();
    }

    // set maximum value of cont cmax

    hist.cmax = 0.0;
    for (i = 1; i <= IcsData.kbinm; ++i)
    if (hist.cmax < hist.cont[i])  hist.cmax = hist.cont[i];
}
//---------------------------------------------------------------------------
double __fastcall TIcsForm::Random_Number(int l)

// random_number for generating a random number between 0 and 1
// using 1 of 6 random number generators
// (each using 3 linear congruential pseudo-random sequences)
// l = number of random number generator (between 1 and 6)

{
    static int   m1 = 259200,  j1 = 7141,  k1 = 54773;
    static int   m2 = 134456,  j2 = 8121,  k2 = 28411;
    static int   m3 = 243000,  j3 = 4561,  k3 = 51349;

    static double r1 = 3.8580247e-6;
    static double r2 = 7.4373773e-6;

    int   i;
    double ran;

    // generate the next terms of the 3 sequences for the l-th generator

    random.i1[l] = (random.i1[l] * j1 + k1) % m1;
    random.i2[l] = (random.i2[l] * j2 + k2) % m2;
    random.i3[l] = (random.i3[l] * j3 + k3) % m3;

    // use the third sequence to get a random number i between 1 and n

    i  = (97 * random.i3[l]) / m3 + 1;

    // set ran = i-th element of x for l-th generator

    ran = random.x[i][l];

    // use the first two sequences to generate a new random number,
    // and store it in the i-th element of x for the l-th generator

    random.x[i][l] = ( (double)random.i1[l]
                      +(double)random.i2[l] * r2 ) * r1;

    return ran;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Gauss_Radius(double *xg, double *yg)
{
    double v1, v2, r, fac;

    while (1)
    {
        v1 = 2.0 * Random_Number(3) - 1.0;
        v2 = 2.0 * Random_Number(4) - 1.0;
        r  = v1*v1 + v2*v2;
        if (r <= 1.0) break;
    }

    fac = sqrt(-2.*log(r)/r);
    *xg = v1*fac;
    *yg = v2*fac;
}
//---------------------------------------------------------------------------
double __fastcall TIcsForm::Get_Gauss(double u)

// get_gauss for comptuing the inverse of the normal probability function
// Ref: "Handbok of Mathematical Functions" (M. Abramowitz & I. A. Stegun)
// p. 933, eq. (26.2.23)

{
    static double c0 = 2.515517, c1 = 0.802853, c2 = 0.010328;
    static double d1 = 1.432788, d2 = 0.189269, d3 = 0.001308;
    double p, t, x;

    // check if u is between 0 and 1

    if (u <= 0.0 || u >= 1.0)
        throw Exception(": Illegal argument in Get_Gauss");

    // calculate function

    p = (u > 0.5) ? 1.0 - u : u;
    t = log(1.0/(p*p));
    t = sqrt(t);
    x = -t + (c0+t*(c1+c2*t))/(1.0+t*(d1+t*(d2+t*d3)));
    if (u > 0.5) x = -x;

    return x;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Add_Shaped_Beam_AP(Complex wm, Complex ws, Complex wt, Complex wb)
{
    int i, j, k, n1, n2;
    Complex wbmst[6], abn, ab4, abn2;

    // set shaped beam, main, sub, and tertiary field vectors

    wbmst[2] = wb;
    wbmst[3] = wm;
    wbmst[4] = ws;
    wbmst[5] = wt;

    // set n1 and n2 for the start and end value in loops

    n1 = 2;

    if (IcsData.PlotType == "Axial") n2 = (num_sb == 1) ? 1 : 2;
    else if (IcsData.PlotType == "Specified Position")
    {
        if(main_field) n2 = 3;
        if(sub_field)  ++n2;
        if(tert_field) ++n2;
    }

    sbap.wdi  = W0;
    sbap.was  = W0;
    sbap.wfc  = W0;
    sbap.wco1 = W0;
    sbap.wco2 = W0;
    sbap.wch2 = W0;

    // calculate aberration polynomial associated with Shaped Beam

    // (calculate distortion terms)

    if(IcsData.dfd != 0.0)
        sbap.wdi -= IcsData.dfd*InputData[AI]->parpro.wb_sli*wb;

    for (i = n1; i <= n2; ++i)
    for (j = n1; j <= n2; ++j)
    for (k = n1; k <= n2; ++k)
    {
        if(i > 2 && j > 2 && k > 2) continue;

        abn  = wabn[i][j][k];
        ab4  = wab4[i][j][k];

        if(abn != W0)
            sbap.wdi += abn*wbmst[i]*wbmst[j]*conj(wbmst[k]);

        if(ab4 != W0)
            sbap.wdi += ab4*conj(wbmst[i])*conj(wbmst[j])*conj(wbmst[k]);
    }
    ap[1].wdi[1] += sbap.wdi;

    // (calculate astigmatism terms)

    for (i = n1; i <= n2; ++i)
    {
        abn  = wabn[i][2][1];
        ab4  = wab4[1][i][2];

        if(abn != W0)
            sbap.was += abn*wbmst[i]*wbmst[2];

        if(ab4 != W0)
            sbap.was += ab4*conj(wbmst[i])*conj(wbmst[2]);
    }
    ap[1].was[1] += sbap.was;


    // (calculate field curvature terms)

    for (j = n1; j <= n2; ++j)
    for (k = n1; k <= n2; ++k)
    {
        if(j > 2 && k > 2) continue;

        abn = wabn[1][j][k];

        if(abn != W0)
            sbap.wfc += abn*wbmst[j]*conj(wbmst[k]);
    }
    ap[1].wfc[1] += sbap.wfc;

    // (calculate coma terms)

    abn  = wabn[1][1][2];
    abn2 = wabn[1][2][1];

    if(abn != W0)
        sbap.wco1 += abn*conj(wbmst[2]);

    if(abn2 != W0)
        sbap.wco2 += abn2*wbmst[2];

    ap[1].wco1[1] += sbap.wco1;
    ap[1].wco2[1] += sbap.wco2;


    // calculate chromatic term

    sbap.wch2 += wabc[2]*wbmst[2];
    ap[1].wch2[1] += sbap.wch2;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Reset_Constant_AP()
{
    ap[1].wdi[1]  -= sbap.wdi;
    ap[1].was[1]  -= sbap.was;
    ap[1].wfc[1]  -= sbap.wfc;
    ap[1].wco1[1] -= sbap.wco1;
    ap[1].wco2[1] -= sbap.wco2;
    ap[1].wco3[1] -= sbap.wco3;
    ap[1].wch2[1] -= sbap.wch2;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Store_Spot(double xspot, double yspot)
{
    int   i, j, i0 = 1, j0 = 1;
    double x0, y0;

    x0 = (xspot-contour.xc)*contour.scale;
    y0 = (yspot-contour.yc)*contour.scale;

    for (j = 1; j <= IcsData.kbin; ++j)
    if (x0 >= hist.xcoor[j] && x0 <= hist.xcoor[j+1])
    {
        j0 = j;
        break;
    }
    else  j0 = -1;

    for (i = 1; i <= IcsData.kbin; ++i)
    if (y0 <= hist.ycoor[i] && y0 >= hist.ycoor[i+1])
    {
        i0 = i;
        break;
    }
    else  i0 = -1;

    if (i0 >= 1 && i0 <= IcsData.kbin && j0 >= 1 && j0 <= IcsData.kbin)
        hist.cont[(j0-1)*IcsData.kbin+i0] += 1.0;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Plot_Contour(TCanvas *pCanvas, const PlotBox& box, int FS)
{
    int    i1, i2, j1, j2, i, j, k, l, m, n;
    int    lflag, istart, jstart = 0;
    double ratio, ce, alpha;
    double xpc, ypc;

    xpc = box.xl + 0.5*grid_length;
    ypc = box.yt + 0.5*grid_length;

    // set i1, i2, j1 and j2

    i1 = IcsData.kbin;
    i2 = i1 - 1;
    j1 = IcsData.kbin;
    j2 = j1 - 1;

    // loop for 80 %, 50 %, 20 % of the peak current density

    for (n = 1; n <= 3; ++n)
    {
        if (n == 1)
        {
            GUIPen(pCanvas, clBlack, 1, FS);
            ratio = 80.0;
        }
        if (n == 2)
        {
            GUIPen(pCanvas, clRed, 1, FS);
            ratio = 50.0;
        }
        if (n == 3)
        {
            GUIPen(pCanvas, clGreen, 1, FS);
            ratio = 20.0;
        }

        ce = 0.01 * ratio * hist.cmax;

        //  set dcont[] = cont[] - ce
        //  if fabs(dcont[] < 1e-20, set dcont[] = 1e-20

        for (i = 1; i <= IcsData.kbinm; ++i)
        {
            hist.dcont[i] = hist.cont[i] - ce;
            if (fabs(hist.dcont[i]) < 1.e-20) hist.dcont[i] = 1.e-20;
        }

        //  set flag arrays dz[] and dr[]

        for (j = 1; j <= j1; ++j)
        for (i = 1; i <= i2; ++i)
        {
            k = (j-1)*IcsData.kbin;
            hist.dr[k+i] = hist.dcont[k+i] * hist.dcont[k+i+1];
        }

        for (j = 1; j <= j2; ++j)
        for (i = 1; i <= i1; ++i)
        {
            k = (j-1)*IcsData.kbin;
            l = k + IcsData.kbin;
            hist.dz[k+i] = hist.dcont[k+i] * hist.dcont[l+i];
        }

        // set m = 0 for start point

        m = 0;

        //  test for start on left-hand z-boundary

        lflag = 1;
        istart = 0;

        left:
        do
        {
            ++istart;
            i = istart;
            j = 0;
            if (hist.dr[j*IcsData.kbin+i] < 0.0) goto eright;
        } while (istart < i2);

        //  test for start on upper r-boundary

        lflag = 2;
        jstart = 0;

        upper:
        do
        {
            ++jstart;
            i = 0;
            j = jstart;
            if (hist.dz[(j-1)*IcsData.kbin+i+1] < 0.0) goto elower;
        } while ( jstart < j2);

        //  test for start on right_hand z-boundary

        lflag = 3;
        istart = 0;

        right:
        do
        {
            ++istart;
            i = istart;
            j = j1;
            if (hist.dr[(j-1)*IcsData.kbin+i] < 0.0) goto eleft;
        } while (istart < i2);

        //  test for start on lower r-boundary

        lflag  = 4;
        jstart = 0;

        lower:
        do
        {
            ++jstart;
            i = i1;
            j = jstart;
            if (hist.dz[(j-1)*IcsData.kbin+i] < 0.0) goto eupper;
        } while (jstart < j2);

        //  test for start on interior radial mesh line

        lflag = 5;
        jstart = 1;

        interior:
        do
        {
            ++jstart;
            istart = 0;
            do
            {
                ++istart;
                i = istart;
                j = jstart;
                if (hist.dr[(j-1)*IcsData.kbin+i] < 0.0) goto eleft;
            } while (istart < i2);
        } while (jstart < j2);

        //  test for start on interior axial mesh line is unnecessary,
        //  since such line will have been plotted

        //  go to end of loop for the next value ce

        goto eloop;

        //  exit from cuurent quadrilateral at right-hand edge

        eright:

        ++j;
        l = (j-1)*IcsData.kbin;
        alpha = hist.dcont[l+i]/(hist.dcont[l+i]-hist.dcont[l+i+1]);
        if(++m > IcsData.kbinm)
            throw Exception(": Too few particles are specified");

        contour.x[m] = xpc +   hist.xcont[j];
        contour.y[m] = ypc - ( hist.ycont[i]
                                 -alpha*(hist.ycont[i]-hist.ycont[i+1]) );
        hist.dr[l+i] = 0.0;
        if (j == j1) goto plote;
        goto ecurrent;

        //  exit from current quadrilateral at lower edge

        elower:

        ++i;
        l = (j-1)*IcsData.kbin;
        alpha = hist.dcont[l+i]/(hist.dcont[l+i]-hist.dcont[l+IcsData.kbin+i]);
        if(++m > IcsData.kbinm)
            throw Exception(": Too few particles are specified");

        contour.x[m] = xpc + ( hist.xcont[j]
                                 -alpha*(hist.xcont[j]-hist.xcont[j+1]) );
        contour.y[m] = ypc -   hist.ycont[i];
        hist.dz[l+i] = 0.0;
        if (i == i1) goto plote;
        goto ecurrent;

        //  exit from current quadrilateral at left-hand edge

        eleft:

        l = (j-1)*IcsData.kbin;
        alpha = hist.dcont[l+i]/(hist.dcont[l+i]-hist.dcont[l+i+1]);
        if(++m > IcsData.kbinm)
            throw Exception(": Too few particles are specified");

        contour.x[m] = xpc +   hist.xcont[j];
        contour.y[m] = ypc - ( hist.ycont[i]
                                 -alpha*(hist.ycont[i]-hist.ycont[i+1]) );
        hist.dr[l+i] = 0.0;
        if (j == 1) goto plote;
        --j;
        goto ecurrent;

        //  exit from current quadrilateral at upper edge

        eupper:

        l = (j-1)*IcsData.kbin;
        alpha = hist.dcont[l+i]/(hist.dcont[l+i]-hist.dcont[l+IcsData.kbin+i]);
        if(++m > IcsData.kbinm)
            throw Exception(": Too few particles are specified");

        contour.x[m] = xpc + ( hist.xcont[j]
                                 -alpha*(hist.xcont[j]-hist.xcont[j+1]) );
        contour.y[m] = ypc - hist.ycont[i];
        hist.dz[l+i] = 0.0;
        if (i == 1) goto plote;
        --i;

        //  determine side of exit from current quadrilateral

        ecurrent:

        l = (j-1)*IcsData.kbin;
        if (hist.dr[l+IcsData.kbin+i] < 0.0) goto eright;
        if (hist.dz[l+i+1]         < 0.0) goto elower;
        if (hist.dr[l+i]           < 0.0) goto eleft;
        if (hist.dz[l+i]           < 0.0) goto eupper;

        //  end of an interior contour forming a closed loop

        //  set final coordinates of loop equal to initial coordinates

        if(++m > IcsData.kbinm)
            throw Exception(": Too few particles are specified");

        contour.x[m] = contour.x[1];
        contour.y[m] = contour.y[1];

        //  plot current density contour line

        plote:

        GUIMove(pCanvas, contour.x[1], contour.y[1], FS);
        for (k = 2; k <= m; ++k)
            GUIDraw(pCanvas, contour.x[k], contour.y[k], FS);

        //  set m = 0 and continue testing for start of an equipotential

        m = 0;
        if (lflag == 1) goto left;
        if (lflag == 2) goto upper;
        if (lflag == 3) goto right;
        if (lflag == 4) goto lower;
        if (lflag == 5) goto interior;

        //  end of loop

        eloop:

        // write headings for the current density contours

        GUIPen(pCanvas, clBlack, 1, FS);
        GUIMove(pCanvas, box.xl-80, box.yt+30, FS);
        GUIDraw(pCanvas, box.xl-10, box.yt+30, FS);

        GUIPen(pCanvas, clRed, 1, FS);
        GUIMove(pCanvas, box.xl-80, box.yt+60, FS);
        GUIDraw(pCanvas, box.xl-10, box.yt+60, FS);

        GUIPen(pCanvas, clGreen, 1, FS);
        GUIMove(pCanvas, box.xl-80, box.yt+90, FS);
        GUIDraw(pCanvas, box.xl-10, box.yt+90, FS);

        GUIFont(pCanvas, clBlack, 7, "Courier New", FS);
        GUIWrite(pCanvas, box.xl-55, box.yt+15, "80%", FS);

        GUIFont(pCanvas, clRed, 7, "Courier New", FS);
        GUIWrite(pCanvas, box.xl-55, box.yt+45, "50%", FS);

        GUIFont(pCanvas, clGreen, 7, "Courier New", FS);
        GUIWrite(pCanvas, box.xl-55, box.yt+75, "20%", FS);

        GUIFont(pCanvas, clBlack, 7, "Courier New", FS);
        GUIWrite(pCanvas, box.xl-55, box.yb-7, "Contour", FS);
        GUIWrite(pCanvas, box.xl-55, box.yb+8, "Diagram", FS);
    }
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Plot_Histogram(TCanvas *pCanvas, const PlotBox box[], int FS)
{
    int    i, k;
    double *tx, *ty;
    double tpx, tpy, db5, txmax, tymax, sx, sy;

    // alloacate tx and ty and initialise them to zero

    tx  = new double[IcsData.kbin+1];
    ty  = new double[IcsData.kbin+1];

    for (k = 1; k <= IcsData.kbin; ++k) tx[k] = ty[k] = 0.0;

    //  collect electrons inside the boxes to obtain the current
    //  per unit length and normalise them                                                        */

    txmax = 0.0;
    tymax = 0.0;
    for (k = 1; k <= IcsData.kbin; ++k)
    {
        sx = 0.0;
        sy = 0.0;
        for (i = 1; i <= IcsData.kbin; ++i)
        {
            sx += hist.cont[(k-1)*IcsData.kbin+i];
            sy += hist.cont[(i-1)*IcsData.kbin+k];
        }
        tx[k] = sx;
        ty[k] = sy;

        if (txmax < tx[k]) txmax = tx[k];
        if (tymax < ty[k]) tymax = ty[k];
    }

    for (k = 1; k <= IcsData.kbin; ++k)
    {
        tx[k] = (txmax > 0.0) ? tx[k]/txmax : 0.0;
        ty[k] = (tymax > 0.0) ? ty[k]/tymax : 0.0;
    }

    // plot the current per unit length distributions

    GUIPen(pCanvas, clGreen, 1, FS);

    db5 = 0.5 * grid_length;
    for (k = 1; k <= IcsData.kbin; ++k)
    {
        tpx = box[1].xl+    db5 + hist.xcont[k];
        tpy = box[1].yt+2.0*db5 - tx[k]*grid_length;
        if (k == 1) GUIMove(pCanvas, tpx, tpy, FS);
        else        GUIDraw(pCanvas, tpx, tpy, FS);
    }

    for (k = 1; k <= IcsData.kbin; ++k)
    {
        tpx = box[3].xl     + ty[k]*grid_length;
        tpy = box[3].yt+db5 - hist.ycont[k];
        if (k == 1) GUIMove(pCanvas, tpx, tpy, FS);
        else        GUIDraw(pCanvas, tpx, tpy, FS);
    }


    // collect electrons inside the stripes to obtaion the current density histogram
    // and normalise them

    txmax = 0.0;
    tymax = 0.0;
    for (k = 1; k <= IcsData.kbin; ++k)
    {
        sx = 0.0;
        sy = 0.0;
        for (i = 1; i <= IcsData.kbin; ++i)
        {
            sx += hist.cont[(k-1)*IcsData.kbin+i];
            sy += hist.cont[(i-1)*IcsData.kbin+k];
        }
        if (k == 1)
        {
            tx[k] = sx;
            ty[k] = sy;
        }
        else
        {
            tx[k] = tx[k-1] + sx;
            ty[k] = ty[k-1] + sy;
        }
        if (txmax < tx[k]) txmax = tx[k];
        if (tymax < ty[k]) tymax = ty[k];
    }

    for (k = 1; k <= IcsData.kbin; ++k)
    {
        tx[k] = (txmax > 0.0) ? tx[k]/txmax : 0.0;
        ty[k] = (tymax > 0.0) ? ty[k]/tymax : 0.0;
    }

    // plot the current density distributions

    GUIPen(pCanvas, clRed, 1, FS);
    for (k = 1; k <= IcsData.kbin; ++k)
    {
        tpx = box[1].xl +     db5 + hist.xcont[k];
        tpy = box[1].yt + 2.0*db5 - tx[k]*grid_length;
        if (k == 1) GUIMove(pCanvas, tpx, tpy, FS);
        else        GUIDraw(pCanvas, tpx, tpy, FS);
    }

    for (k = 1; k <= IcsData.kbin; ++k)
    {
        tpx = box[3].xl +      ty[k]*grid_length;
        tpy = box[3].yt + db5 -hist.ycont[k];
        if (k == 1) GUIMove(pCanvas, tpx, tpy, FS);
        else        GUIDraw(pCanvas, tpx, tpy, FS);
    }

    GUIFont(pCanvas, clRed, 7, "Courier New", FS);
    GUIWrite(pCanvas, box[1].xl-25, box[1].yt-15, "Current", FS);

    GUIFont(pCanvas, clGreen, 7, "Courier New", FS);
    GUIWrite(pCanvas, box[1].xl+100, box[1].yt-15, "Current/unit length", FS);

    GUIFont(pCanvas, clRed, 7, "Courier New", FS);
    GUIWrite(pCanvas, box[3].xl+100, box[3].yt-15, "Current", FS);

    GUIFont(pCanvas, clGreen, 7, "Courier New", FS);
    GUIWrite(pCanvas, box[3].xl+35, box[3].yb+5, "Current/unit length", FS);

    delete[] tx;
    delete[] ty;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Resize_ComboBox(TComboBox* ComboBox)
{
        ComboBox->Width  = (int)(ratio_w * ComboBox->Width);
        ComboBox->Height = (int)(ratio_h * ComboBox->Height);
        ComboBox->Top    = (int)(ratio_h * ComboBox->Top);
        ComboBox->Left   = (int)(ratio_w * ComboBox->Left);
        ComboBox->Font->Size  = (int)(ratio_w * ComboBox->Font->Size);
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Resize_UpDown(TUpDown* UpDown)
{
        UpDown->Width  = (int)(ratio_w * UpDown->Width);
        UpDown->Height = (int)(ratio_h * UpDown->Height);
        UpDown->Top    = (int)(ratio_h * UpDown->Top);
        UpDown->Left   = (int)(ratio_w * UpDown->Left);
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Resize_Edit(TEdit* Edit)
{
        Edit->Width  = (int)(ratio_w * Edit->Width);
        Edit->Height = (int)(ratio_h * Edit->Height);
        Edit->Top    = (int)(ratio_h * Edit->Top);
        Edit->Left   = (int)(ratio_w * Edit->Left);
        Edit->Font->Size  = (int)(ratio_w * Edit->Font->Size);
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Resize_Label(TLabel* Label)
{
        Label->Width  = (int)(ratio_w * Label->Width);
        Label->Height = (int)(ratio_h * Label->Height);
        Label->Top    = (int)(ratio_h * Label->Top);
        Label->Left   = (int)(ratio_w * Label->Left);
        Label->Font->Size  = (int)(ratio_w * Label->Font->Size);
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::FormActivate(TObject *Sender)
{
        if(++active_count > 1) return;

        IcsForm->Width  = (int)(ratio_w * IcsForm->Width);
        IcsForm->Height = (int)(ratio_h * IcsForm->Height);

        Panel1->Width  = (int)(ratio_w * Panel1->Width);
        Panel1->Height = (int)(ratio_h * Panel1->Height);
        Panel1->Top    = (int)(ratio_h * Panel1->Top);
        Panel1->Left   = (int)(ratio_w * Panel1->Left);
//        Panel1->Font->Size  = (int)(ratio_w * Panel1->Font->Size);

        Button1->Width  = (int)(ratio_w * Button1->Width);
        Button1->Height = (int)(ratio_h * Button1->Height);
        Button1->Top    = (int)(ratio_h * Button1->Top);
        Button1->Left   = (int)(ratio_w * Button1->Left);
        Button1->Font->Size  = (int)(ratio_w * Button1->Font->Size);

        CloseButton->Width  = (int)(ratio_w * CloseButton->Width);
        CloseButton->Height = (int)(ratio_h * CloseButton->Height);
        CloseButton->Top    = (int)(ratio_h * CloseButton->Top);
        CloseButton->Left   = (int)(ratio_w * CloseButton->Left);
        CloseButton->Font->Size  = (int)(ratio_w * CloseButton->Font->Size);

        CheckBox1->Width  = (int)(ratio_w * CheckBox1->Width);
        CheckBox1->Height = (int)(ratio_h * CheckBox1->Height);
        CheckBox1->Top    = (int)(ratio_h * CheckBox1->Top);
        CheckBox1->Left   = (int)(ratio_w * CheckBox1->Left);
        CheckBox1->Font->Size  = (int)(ratio_w * CheckBox1->Font->Size);

        Resize_ComboBox(ComboBox1);
        Resize_ComboBox(ComboBox2);
        Resize_ComboBox(ComboBox3);

        Resize_UpDown(UpDown1);
        Resize_UpDown(UpDown2);
        Resize_UpDown(UpDown3);

        Resize_Edit(Edit1);
        Resize_Edit(Edit2);
        Resize_Edit(Edit3);
        Resize_Edit(Edit4);
        Resize_Edit(Edit5);
        Resize_Edit(Edit6);
        Resize_Edit(Edit7);
        Resize_Edit(Edit8);
        Resize_Edit(Edit9);
        Resize_Edit(Edit10);
        Resize_Edit(Edit11);
        Resize_Edit(Edit12);
        Resize_Edit(Edit13);
        Resize_Edit(Edit14);
        Resize_Edit(Edit15);
        Resize_Edit(Edit16);
        Resize_Edit(Edit17);

        Resize_Label(Label1);
        Resize_Label(Label2);
        Resize_Label(Label3);
        Resize_Label(Label4);
        Resize_Label(Label5);
        Resize_Label(Label6);
        Resize_Label(Label7);
        Resize_Label(Label8);
        Resize_Label(Label9);
        Resize_Label(Label10);
        Resize_Label(Label11);
        Resize_Label(Label12);
        Resize_Label(Label13);
        Resize_Label(Label14);
        Resize_Label(Label15);
        Resize_Label(Label16);
        Resize_Label(Label17);
        Resize_Label(Label19);
        Resize_Label(Label20);
        Resize_Label(Label21);
        Resize_Label(Label22);
        Resize_Label(Label23);
        Resize_Label(Label24);
        Resize_Label(Label26);
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Edit1KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit1->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Edit2KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit2->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Edit3KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit3->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Edit4KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit4->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Edit5KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit5->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Edit6KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit6->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Edit7KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit7->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Edit8KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit8->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Edit9KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit9->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Edit13KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit13->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Edit14KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit14->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Edit15KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit15->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Edit16KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit16->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TIcsForm::Edit17KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        Edit17->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------

void __fastcall TIcsForm::CloseButtonClick(TObject *Sender)
{
        Close();
}
//---------------------------------------------------------------------------

