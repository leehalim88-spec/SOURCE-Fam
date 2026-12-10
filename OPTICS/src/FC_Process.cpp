//---------------------------------------------------------------------------

#include <vcl.h>
#pragma hdrstop

#include "FC_Process.h"
//---------------------------------------------------------------------------
#pragma package(smart_init)
#pragma resource "*.dfm"
TFCP_Form *FCP_Form;
//---------------------------------------------------------------------------
__fastcall TFCP_Form::TFCP_Form(TComponent* Owner)
        : TForm(Owner)
{
}
//---------------------------------------------------------------------------
void __fastcall TFCP_Form::CreateParams(TCreateParams &Params)
{
    TForm::CreateParams(Params);
    Params.Style &= ~WS_CAPTION;
}

