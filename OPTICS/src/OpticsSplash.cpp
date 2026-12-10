//---------------------------------------------------------------------------
#include <vcl.h>
#pragma hdrstop

#include "OpticsSplash.h"
//---------------------------------------------------------------------------
#pragma package(smart_init)
#pragma resource "*.dfm"
TMEBS_Optics *MEBS_Optics;
//---------------------------------------------------------------------------
__fastcall TMEBS_Optics::TMEBS_Optics(TComponent* Owner)
    : TForm(Owner)
{
}
//---------------------------------------------------------------------------
void __fastcall TMEBS_Optics::Timer1Timer(TObject *Sender)
{
    Close();
}
//---------------------------------------------------------------------------
void __fastcall TMEBS_Optics::CreateParams(TCreateParams &Params)
{
    TForm::CreateParams(Params);
    Params.Style &= ~WS_CAPTION;
}
//---------------------------------------------------------------------------
void __fastcall TMEBS_Optics::FormClose(TObject *Sender,
      TCloseAction &Action)
{
    Action = caFree;
}
//---------------------------------------------------------------------------

