//---------------------------------------------------------------------------

#include <vcl.h>
#pragma hdrstop

#include "Display.h"
//---------------------------------------------------------------------------
#pragma package(smart_init)
#pragma resource "*.dfm"
TDisplayForm *DisplayForm;
//---------------------------------------------------------------------------
__fastcall TDisplayForm::TDisplayForm(TComponent* Owner)
        : TForm(Owner)
{
}
//---------------------------------------------------------------------------
