//---------------------------------------------------------------------------

#include <vcl.h>
#pragma hdrstop

#include "AberMain.h"
#include "ChildWin.h"
#include "AberGRA.h"
#include "DynaEDForm.h"

#include "Unit_Overall.h"
//---------------------------------------------------------------------------
#pragma package(smart_init)
#pragma resource "*.dfm"
TUnitOverall_Form *UnitOverall_Form;
//---------------------------------------------------------------------------
__fastcall TUnitOverall_Form::TUnitOverall_Form(TComponent* Owner)
        : TForm(Owner)
{
}
//---------------------------------------------------------------------------
void __fastcall TUnitOverall_Form::CreateParams(TCreateParams &Params)
{
    TForm::CreateParams(Params);
    Params.Style &= ~WS_CAPTION;
}
//---------------------------------------------------------------------------
void __fastcall TUnitOverall_Form::Unit_RadioButtonClick(TObject *Sender)
{
        Overall_RadioButton->Checked = false;
}
//---------------------------------------------------------------------------
void __fastcall TUnitOverall_Form::Overall_RadioButtonClick(TObject *Sender)
{
        Unit_RadioButton->Checked = false;
}
//---------------------------------------------------------------------------
void __fastcall TUnitOverall_Form::OK_ButtonClick(TObject *Sender)
{
        int dot_pos;
        int FS=0;
        String afname;

        if(Unit_RadioButton->Checked)
        {
                dot_pos  = InputData[AI]->Caption.Pos('.');
                afname   = InputData[AI]->Caption.Delete(dot_pos+1, 3) + "axv";
                OpticsAber->Show_Output_AF_File(afname);
                Plot_Original_Fields(InputData[AI]->Image2, InputData[AI]->RichEdit2, afname, "Electrostatic Unit Potential", 1, 1, FS);
        }
        else
        {
                Close();

                ElensDefForm = new TNewEDForm(Application, InputData[AI]->mesh.n_pot);
                ElensDefForm->Show();
        }
}
//---------------------------------------------------------------------------
void __fastcall TUnitOverall_Form::Cancel_ButtonClick(TObject *Sender)
{
        Close();
}
//---------------------------------------------------------------------------
