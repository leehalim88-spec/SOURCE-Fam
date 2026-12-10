//---------------------------------------------------------------------------
#include <vcl.h>
#include <stdio.h>
#pragma hdrstop

#include "AberMain.h"
#include "AberIO.h"
#include "FieldFEM.h"
#include "potCOM.h"
#include "DynaForm.h"
#include "DynaEDForm.h"
#include "ChildWin.h"
#include "Unit_Overall.h"

USEUNIT("sysobj.cpp");

//---------------------------------------------------------------------------
#pragma package(smart_init)

TNewEDForm *ElensDefForm;

__fastcall TNewEDForm::TNewEDForm(TComponent* Owner, int Count)
    : TForm(Owner, 1)
{
    int i;

    TBorderIcons tempBI = BorderIcons;
    tempBI >> biMaximize >> biMinimize;
    BorderIcons = tempBI;
    BorderStyle = bsDialog;
    AutoScroll = true;


    for(i=0; i <= 50; ++i) Vol[i] = 0;

    //  set properties for the dynamic form

    Height = 200*ratio_h;
    if(Count > 1)
        Width  = (Count+1)*60*ratio_w;
    else
        Width  = 300*ratio_w;

    Position = poDefaultPosOnly;

    title          = new TLabel(this);
    title->Parent  = this;
    title->Top     = (int)(10*ratio_h);
    title->Left    = (int)(10*ratio_w);
    title->Font->Size = (int)(8*ratio_w);

    if(Count > 1)
    {
        Caption = "Electrode Voltages";
        title->Caption = IntToStr(Count) +" Electrode voltages:";
        EleNum = Count;

        for(i=1; i <= Count; ++i)
        {
            Vol[i]           = new TEdit(this);
            Vol[i]->Parent   = this;
            Vol[i]->Top      = (int)(35*ratio_h);
            Vol[i]->Left     = (int)((10+60*(i-1))*ratio_w);
            Vol[i]->Height   = (int)(24*ratio_w);
            Vol[i]->Width    = (int)(60*ratio_w);

            Vol[i]->Text     = String(InputData[AI]->Ele_Voltages[i]);

            if(i == 1)
                Vol[ 1]->OnKeyDown = Vol_01KeyDown;
            else if(i == 2)
                Vol[ 2]->OnKeyDown = Vol_02KeyDown;
            else if(i == 3)
                Vol[ 3]->OnKeyDown = Vol_03KeyDown;
            else if(i == 4)
                Vol[ 4]->OnKeyDown = Vol_04KeyDown;
            else if(i == 5)
                Vol[ 5]->OnKeyDown = Vol_05KeyDown;
            else if(i == 6)
                Vol[ 6]->OnKeyDown = Vol_06KeyDown;
            else if(i == 7)
                Vol[ 7]->OnKeyDown = Vol_07KeyDown;
            else if(i == 8)
                Vol[ 8]->OnKeyDown = Vol_08KeyDown;
            else if(i == 9)
                Vol[ 9]->OnKeyDown = Vol_09KeyDown;
            else if(i == 10)
                Vol[10]->OnKeyDown = Vol_10KeyDown;
            else if(i == 11)
                Vol[11]->OnKeyDown = Vol_11KeyDown;
            else if(i == 12)
                Vol[12]->OnKeyDown = Vol_12KeyDown;
            else if(i == 13)
                Vol[13]->OnKeyDown = Vol_13KeyDown;
            else if(i == 14)
                Vol[14]->OnKeyDown = Vol_14KeyDown;
            else if(i == 15)
                Vol[15]->OnKeyDown = Vol_15KeyDown;
            else if(i == 16)
                Vol[16]->OnKeyDown = Vol_16KeyDown;
            else if(i == 17)
                Vol[17]->OnKeyDown = Vol_17KeyDown;
            else if(i == 18)
                Vol[18]->OnKeyDown = Vol_18KeyDown;
            else if(i == 19)
                Vol[19]->OnKeyDown = Vol_19KeyDown;
            else if(i == 20)
                Vol[20]->OnKeyDown = Vol_20KeyDown;

            else if(i == 21)
                Vol[21]->OnKeyDown = Vol_21KeyDown;
            else if(i == 22)
                Vol[22]->OnKeyDown = Vol_22KeyDown;
            else if(i == 23)
                Vol[23]->OnKeyDown = Vol_23KeyDown;
            else if(i == 24)
                Vol[24]->OnKeyDown = Vol_24KeyDown;
            else if(i == 25)
                Vol[25]->OnKeyDown = Vol_25KeyDown;
            else if(i == 26)
                Vol[26]->OnKeyDown = Vol_26KeyDown;
            else if(i == 27)
                Vol[27]->OnKeyDown = Vol_27KeyDown;
            else if(i == 28)
                Vol[28]->OnKeyDown = Vol_28KeyDown;
            else if(i == 29)
                Vol[29]->OnKeyDown = Vol_29KeyDown;
            else if(i == 30)
                Vol[20]->OnKeyDown = Vol_30KeyDown;

            else if(i == 31)
                Vol[33]->OnKeyDown = Vol_31KeyDown;
            else if(i == 32)
                Vol[32]->OnKeyDown = Vol_32KeyDown;
            else if(i == 33)
                Vol[33]->OnKeyDown = Vol_33KeyDown;
            else if(i == 34)
                Vol[34]->OnKeyDown = Vol_34KeyDown;
            else if(i == 35)
                Vol[35]->OnKeyDown = Vol_35KeyDown;
            else if(i == 36)
                Vol[36]->OnKeyDown = Vol_36KeyDown;
            else if(i == 37)
                Vol[37]->OnKeyDown = Vol_37KeyDown;
            else if(i == 38)
                Vol[38]->OnKeyDown = Vol_38KeyDown;
            else if(i == 39)
                Vol[39]->OnKeyDown = Vol_39KeyDown;
            else if(i == 40)
                Vol[20]->OnKeyDown = Vol_40KeyDown;

            else if(i == 41)
                Vol[44]->OnKeyDown = Vol_41KeyDown;
            else if(i == 42)
                Vol[42]->OnKeyDown = Vol_42KeyDown;
            else if(i == 43)
                Vol[43]->OnKeyDown = Vol_43KeyDown;
            else if(i == 44)
                Vol[44]->OnKeyDown = Vol_44KeyDown;
            else if(i == 45)
                Vol[45]->OnKeyDown = Vol_45KeyDown;
            else if(i == 46)
                Vol[46]->OnKeyDown = Vol_46KeyDown;
            else if(i == 47)
                Vol[47]->OnKeyDown = Vol_47KeyDown;
            else if(i == 48)
                Vol[48]->OnKeyDown = Vol_48KeyDown;
            else if(i == 49)
                Vol[49]->OnKeyDown = Vol_49KeyDown;
            else if(i == 50)
                Vol[20]->OnKeyDown = Vol_50KeyDown;
        }
    }
    else
    {
        Caption = "Deflection Harmonics";
        title->Caption = "Deflection harmonics' order: ";

        OrderBox         = new TComboBox(this);
        OrderBox->Parent = this;
        OrderBox->Top    = (int)(10*ratio_h);
        OrderBox->Left   = (int)((title->Width + 15)*ratio_w);
        OrderBox->Height = (int)(24*ratio_w);
        OrderBox->Width  = (int)(50*ratio_w);
        OrderBox->Style  = csDropDownList;
        for(i=1; i <= 3; i += 2) OrderBox->Items->Add(IntToStr(i));
        OrderBox->Text = '1';
    }

    OKButton          = new TButton(this);
    OKButton->Parent  = this;
    OKButton->Height  = (int)(25*ratio_h);
    OKButton->Width   = (int)(60*ratio_w);
    OKButton->Top     = (int)(Height-110*ratio_h);
    OKButton->Left    = (int)(Width - 1.5*OKButton->Width*ratio_w);
    OKButton->Caption = "OK";
    OKButton->OnClick = OKButtonClick;

    CloseButton          = new TButton(this);
    CloseButton->Parent  = this;
    CloseButton->Height  = (int)(25*ratio_h);
    CloseButton->Width   = (int)(60*ratio_w);
    CloseButton->Top     = (int)(Height-70*ratio_h);
    CloseButton->Left    = (int)(Width - 1.5*CloseButton->Width*ratio_w);
    CloseButton->Caption = "Close";
    CloseButton->OnClick = CloseButtonClick;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_01KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[1]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_02KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[2]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_03KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[3]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_04KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[4]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_05KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[5]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_06KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[6]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_07KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[7]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_08KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[8]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_09KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[9]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_10KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[10]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_11KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[11]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_12KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[12]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_13KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[13]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_14KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[14]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_15KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[15]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_16KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[16]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_17KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[17]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_18KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[18]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_19KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[19]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_20KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[20]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_21KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[21]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_22KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[22]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_23KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[23]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_24KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[24]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_25KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[25]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_26KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[26]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_27KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[27]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_28KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[28]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_29KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[29]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_30KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[30]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_31KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[31]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_32KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[32]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_33KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[33]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_34KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[34]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_35KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[35]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_36KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[36]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_37KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[37]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_38KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[38]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_39KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[39]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_40KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[40]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_41KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[41]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_42KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[42]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_43KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[43]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_44KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[44]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_45KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[45]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_46KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[46]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_47KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[47]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_48KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[48]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_49KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[49]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::Vol_50KeyDown(TObject *Sender, WORD &Key, TShiftState Shift)
{
        Vol[50]->Font->Color = clWindowText;
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::OKButtonClick(TObject * Sender)
{
    int i, dot_pos;
    int FS=0;
    String message, afname;

    try
    {
        if(Caption == "Electrode Voltages")
        {
//            EleNum = (title->Caption.SubString(1, 2)).ToInt();

            vele = new double[EleNum+1];

            for(i=1; i <= EleNum; ++i)
                if( !Check_Valid_Data (Vol[i]->Text) )
                {
                    Vol[i]->Font->Color = clRed;
                    message = ": Invalid data in electrode voltage " + IntToStr(i);
                    throw Exception(message);
                }
                else vele[i] = Vol[i]->Text.ToDouble();

                if(UnitOverall_Form->Overall_RadioButton->Checked)
                {
                        Compute_Elens_Overall_Axial_Potential(EleNum, vele);

                        dot_pos  = InputData[AI]->Caption.Pos('.');
                        afname   = InputData[AI]->Caption.Delete(dot_pos+1, 3) + "oxv";

                        InputData[AI]->RichEdit2->Clear();
                        InputData[AI]->RichEdit2->Lines->LoadFromFile(afname);

                        Plot_Original_Fields(InputData[AI]->Image2, InputData[AI]->RichEdit2, afname, "Electrostatic Unit Potential", 1, 1, FS);

                        InputData[AI]->Panel4->Caption = afname;

                        InputData[AI]->Number_of_Electrodes = EleNum;
                        for(i=1; i <= EleNum; ++i)
                                InputData[AI]->Ele_Voltages[i] = vele[i];

                        delete[] vele;

                        return;
                }
                else
                        Compute_Elens_Potential(EleNum, vele);

            InputData[AI]->Number_of_Electrodes = EleNum;
            for(i=1; i <= EleNum; ++i)
                InputData[AI]->Ele_Voltages[i] = vele[i];


            delete[] vele;
        }
        else
        {
            if( !Check_Valid_Data (OrderBox->Text) )
            {
                    message = ": Invalid data in harmonic order";
                    throw Exception(message);
            }
            else
                H13 = OrderBox->Text.ToInt();

            int m_def;
            m_def = (InputData[AI]->mesh.inc).find("Def Coil");

            if( m_def >= 0)
                Compute_Def_Potential(InputData[AI]->mesh.n_coil, H13);
            else
                Compute_Def_Potential(1, H13);
        }

        if(EquiPotForm != NULL) delete EquiPotForm;

        EquiPotForm = new TNewForm(Application, 1);
        EquiPotForm->Show();
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TNewEDForm::CloseButtonClick(TObject * Sender)
{
    Close();
}

