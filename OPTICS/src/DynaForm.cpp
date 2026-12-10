//---------------------------------------------------------------------------
#include <vcl.h>
#include <stdio.h>
#pragma hdrstop

#include "AberMain.h"
#include "AberIO.h"
#include "ChildWin.h"
#include "AberGRA.h"
//#include "AberPlot.h"
#include "FieldFEM.h"
#include "potCOM.h"
#include "DynaEDForm.h"
#include "DynaForm.h"

//---------------------------------------------------------------------------
#pragma package(smart_init)
TNewForm *EquiPotForm;

__fastcall TNewForm::TNewForm(TComponent* Owner, int Count)
    : TForm(Owner, 1)
{
    int i;
    char cmin_pot[21], cmax_pot[21];

    TBorderIcons tempBI = BorderIcons;
    tempBI >> biMaximize >> biMinimize;
    BorderIcons = tempBI;
    BorderStyle = bsDialog;
    AutoScroll = true;

    sprintf(cmin_pot, "%8.2e", min_pot);
    sprintf(cmax_pot, "%8.2e", max_pot);

    for(i=0; i <= 5; ++i)
    {
        sec_ref[i] = 0;
        PotIni [i] = 0;
        PotFin [i] = 0;
        PotStep[i] = 0;
    }

    //  set properties for the dynamic form

    Height = (int)(320*ratio_h);
    Width  = (int)(450*ratio_w);
    Position = poScreenCenter;
    Caption = "Equi-potential Sections";

    L_MinPot             = new TLabel(this);
    L_MinPot->Parent     = this;
    L_MinPot->Top        = (int)(10*ratio_h);
    L_MinPot->Left       = (int)(10*ratio_w);
    L_MinPot->Font->Size = (int)(8*ratio_w);
    L_MinPot->Caption    = "Min. potential";

    MinPot               = new TEdit(this);
    MinPot->Parent       = this;
    MinPot->Top          = (int)(10*ratio_h);
    MinPot->Left         = (int)((15+L_MinPot->Width)*ratio_w);
    MinPot->Height       = (int)(24*ratio_h);
    MinPot->Width        = (int)(60*ratio_w);
    MinPot->Font->Size   = (int)(8*ratio_w);
    MinPot->Text         = String(cmin_pot);
    MinPot->ReadOnly     = true;

    L_MaxPot             = new TLabel(this);
    L_MaxPot->Parent     = this;
    L_MaxPot->Top        = (int)(10*ratio_h);
    L_MaxPot->Left       = (int)((100+L_MinPot->Width)*ratio_w);
    L_MaxPot->Font->Size = (int)(8*ratio_w);
    L_MaxPot->Caption    = "Max. potential";

    MaxPot               = new TEdit(this);
    MaxPot->Parent       = this;
    MaxPot->Top          = (int)(10*ratio_h);
    MaxPot->Left         = (int)((106+L_MinPot->Width+L_MaxPot->Width)*ratio_w);
    MaxPot->Height       = (int)(24*ratio_h);
    MaxPot->Width        = (int)(60*ratio_w);
    MaxPot->Font->Size   = (int)(8*ratio_w);
    MaxPot->Text         = String(cmax_pot);
    MaxPot->ReadOnly     = true;

    SectionNum             = new TLabel(this);
    SectionNum->Parent     = this;
    SectionNum->Top        = (int)(60*ratio_h);
    SectionNum->Left       = (int)(10*ratio_w);
    SectionNum->Font->Size = (int)(8*ratio_w);
    SectionNum->Caption    = "The number of sections for equi-potentials";

    SectionBox             = new TComboBox(this);
    SectionBox->Parent     = this;
    SectionBox->Top        = (int)(60*ratio_h);
    SectionBox->Left       = (int)((SectionNum->Width + 15)*ratio_w);
    SectionBox->Height     = (int)(24*ratio_h);
    SectionBox->Width      = (int)(60*ratio_w);
    SectionBox->Font->Size = (int)(8*ratio_w);
    for(i=1; i <= 5; ++i) SectionBox->Items->Add(IntToStr(i));
    SectionBox->Text = IntToStr(Count);

/*
    PotValues             = new TLabel(this);
    PotValues->Parent     = this;
    PotValues->Top        = (int)(90*ratio_h);
    PotValues->Left       = (int)(90*ratio_w);
    PotValues->Font->Size = (int)(8*ratio_w);
    PotValues->Caption = "Initial            Final        Increment";
*/

    PotValue1             = new TLabel(this);
    PotValue1->Parent     = this;
    PotValue1->Top        = (int)(90*ratio_h);
    PotValue1->Left       = (int)(90*ratio_w);
    PotValue1->Font->Size = (int)(8*ratio_w);
    PotValue1->Caption = "Initial";

    PotValue2             = new TLabel(this);
    PotValue2->Parent     = this;
    PotValue2->Top        = (int)(90*ratio_h);
    PotValue2->Left       = (int)(145*ratio_w);
    PotValue2->Font->Size = (int)(8*ratio_w);
    PotValue2->Caption = "Final";

    PotValue3             = new TLabel(this);
    PotValue3->Parent     = this;
    PotValue3->Top        = (int)(90*ratio_h);
    PotValue3->Left       = (int)(200*ratio_w);
    PotValue3->Font->Size = (int)(8*ratio_w);
    PotValue3->Caption = "Increment";

    Set_Ini_Final_Step();

    OKButton          = new TButton(this);
    OKButton->Parent  = this;
    OKButton->Top     = (int)(Height-80*ratio_h);
    OKButton->Left    = (int)(220*ratio_w);
    OKButton->Height  = (int)(25*ratio_h);
    OKButton->Width   = (int)(80*ratio_w);
    OKButton->Caption = "OK";

    SectionBox->OnClick = SectionBoxClick;

    OKButton->OnClick = OKButtonClick;

    CloseButton          = new TButton(this);
    CloseButton->Parent  = this;
    CloseButton->Height  = (int)(25*ratio_h);
    CloseButton->Width   = (int)(80*ratio_w);
    CloseButton->Top     = (int)(Height-80*ratio_h);
    CloseButton->Left    = (int)(320*ratio_w);
    CloseButton->Caption = "Close";
    CloseButton->OnClick = CloseButtonClick;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::Set_Ini_Final_Step()
{
    int i, n_section;
    double stp_pot;
    char cmin_pot[21], cmax_pot[21], cstp_pot[21];

    n_section = SectionBox->Text.ToInt();

    for(i=1; i <= n_section; ++i)
    {
        sec_ref[i]             = new TLabel(this);
        sec_ref[i]->Parent     = this;
        sec_ref[i]->Top        = (int)((90+22*i)*ratio_h);
        sec_ref[i]->Left       = (int)(10*ratio_w);
        sec_ref[i]->Font->Size = (int)(8*ratio_w);
        sec_ref[i]->Caption = "Section "+ IntToStr(i);

        PotIni[i]           = new TEdit(this);
        PotIni[i]->Parent   = this;
        PotIni[i]->Top      = (int)((90+22*i)*ratio_h);
        PotIni[i]->Left     = (int)(75*ratio_w);
        PotIni[i]->Height   = (int)(24*ratio_h);
        PotIni[i]->Width    = (int)(60*ratio_w);
        PotIni[i]->Font->Size = (int)(8*ratio_w);

        PotFin[i]           = new TEdit(this);
        PotFin[i]->Parent   = this;
        PotFin[i]->Top      = (int)((90+22*i)*ratio_h);
        PotFin[i]->Left     = (int)(135*ratio_w);
        PotFin[i]->Height   = (int)(24*ratio_h);
        PotFin[i]->Width    = (int)(60*ratio_w);
        PotFin[i]->Font->Size = (int)(8*ratio_w);

        PotStep[i]          = new TEdit(this);
        PotStep[i]->Parent  = this;
        PotStep[i]->Top     = (int)((90+22*i)*ratio_h);
        PotStep[i]->Left    = (int)(195*ratio_w);
        PotStep[i]->Height  = (int)(24*ratio_h);
        PotStep[i]->Width   = (int)(60*ratio_w);
        PotStep[i]->Font->Size = (int)(8*ratio_w);

        if(i == 1)
        {
                PotIni [1]->OnKeyDown = PotIni_01KeyDown;
                PotFin [1]->OnKeyDown = PotFin_01KeyDown;
                PotStep[1]->OnKeyDown = PotStep_01KeyDown;
        }
        else if(i == 2)
        {
                PotIni [2]->OnKeyDown = PotIni_02KeyDown;
                PotFin [2]->OnKeyDown = PotFin_02KeyDown;
                PotStep[2]->OnKeyDown = PotStep_02KeyDown;
        }
        else if(i == 3)
        {
                PotIni [3]->OnKeyDown = PotIni_03KeyDown;
                PotFin [3]->OnKeyDown = PotFin_03KeyDown;
                PotStep[3]->OnKeyDown = PotStep_03KeyDown;
        }
        else if(i == 4)
        {
                PotIni [4]->OnKeyDown = PotIni_04KeyDown;
                PotFin [4]->OnKeyDown = PotFin_04KeyDown;
                PotStep[4]->OnKeyDown = PotStep_04KeyDown;
        }
        else if(i == 5)
        {
                PotIni [5]->OnKeyDown = PotIni_05KeyDown;
                PotFin [5]->OnKeyDown = PotFin_05KeyDown;
                PotStep[5]->OnKeyDown = PotStep_05KeyDown;
        }
    }

    stp_pot = (max_pot-min_pot)/20.0;

    sprintf(cmin_pot, "%8.2e", min_pot);
    sprintf(cmax_pot, "%8.2e", max_pot);
    sprintf(cstp_pot, "%8.2e", stp_pot);

    PotIni [1]->Text     = String(cmin_pot);
    PotFin [1]->Text     = String(cmax_pot);
    PotStep[1]->Text     = String(cstp_pot);
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::PotIni_01KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        PotIni[1]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::PotFin_01KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        PotFin[1]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::PotStep_01KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        PotStep[1]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::PotIni_02KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        PotIni[2]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::PotFin_02KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        PotFin[2]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::PotStep_02KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        PotStep[2]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::PotIni_03KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        PotIni[3]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::PotFin_03KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        PotFin[3]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::PotStep_03KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        PotStep[3]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::PotIni_04KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        PotIni[4]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::PotFin_04KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        PotFin[4]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::PotStep_04KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        PotStep[4]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::PotIni_05KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        PotIni[5]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::PotFin_05KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        PotFin[5]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::PotStep_05KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        PotStep[5]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::SectionBoxClick(TObject * Sender)
{
    int i;

    SectionBox->Font->Color = clWindowText;

    for(i=0; i <= 5; ++i)
    {
        delete sec_ref[i];
        delete PotIni [i];
        delete PotFin [i];
        delete PotStep[i];
        sec_ref[i] = 0;
        PotIni [i] = 0;
        PotFin [i] = 0;
        PotStep[i] = 0;
    }

    Set_Ini_Final_Step();
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::OKButtonClick(TObject *Sender)
{
    int n;
    int FS=0;

    try
    {
        //  set equi-potential parameters

        if( !Check_Valid_Data (SectionBox->Text) )
        {
                SectionBox->Font->Color = clRed;
                throw Exception(": Invalid data in Equi-Potential section");
        }
        else
                InputData[AI]->n_section = InputData[AI]->mesh.n_section = SectionBox->Text.ToInt();

        if(InputData[AI]->Panel2->Caption != "EQUI POT")
        {
          InputData[AI]->Zoom2_H = InputData[AI]->Zoom2_V = 1.0;
          InputData[AI]->Panel2->Width =InputData[AI]->Panel2_Width0;
          InputData[AI]->Panel2->Height =InputData[AI]->Panel2_Height0;
        }

        for(n=1; n <= InputData[AI]->mesh.n_section; ++n)
        {
                if( !Check_Valid_Data (PotIni [n]->Text) )
                {
                        PotIni[n]->Font->Color = clRed;
                        throw Exception(": Invalid data in initial potential in Section" + IntToStr(n));
                }
                else
                        InputData[AI]->pot_ini [n] = InputData[AI]->mesh.pot_ini [n] = PotIni [n]->Text.ToDouble();

                if( !Check_Valid_Data (PotFin [n]->Text) )
                {
                        PotFin[n]->Font->Color = clRed;
                        throw Exception(": Invalid data in final potential in Section" + IntToStr(n));
                }
                else
                        InputData[AI]->pot_fin [n] = InputData[AI]->mesh.pot_fin [n] = PotFin [n]->Text.ToDouble();

                if( !Check_Valid_Data (PotStep[n]->Text) )
                {
                        PotStep[n]->Font->Color = clRed;
                        throw Exception(": Invalid data in increment potential in Section" + IntToStr(n));
                }
                else
                        InputData[AI]->pot_step[n] = InputData[AI]->mesh.pot_step[n] = PotStep[n]->Text.ToDouble();
        }

        Plot_EquiPot_Lines(InputData[AI]->Image2, 1, FS);


//    Close();
//    if(ElensDefForm != NULL) ElensDefForm->Close();


        InputData[AI]->Panel2->Caption = "EQUI POT";

        InputData[AI]->Panel2->Visible = true;

        InputData[AI]->Panel6->Caption = "Equi-Potential Lines";

        InputData[AI]->Panel6->Visible = true;

        InputData[AI]->n_section = InputData[AI]->mesh.n_section;
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TNewForm::CloseButtonClick(TObject * Sender)
{
    Close();
}



