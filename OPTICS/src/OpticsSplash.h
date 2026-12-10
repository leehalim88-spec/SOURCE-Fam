//---------------------------------------------------------------------------
#ifndef OpticsSplashH
#define OpticsSplashH
//---------------------------------------------------------------------------
#include <Classes.hpp>
#include <Controls.hpp>
#include <StdCtrls.hpp>
#include <Forms.hpp>
#include <ExtCtrls.hpp>
#include <Graphics.hpp>
//---------------------------------------------------------------------------
class TMEBS_Optics : public TForm
{
__published:	// IDE-managed Components
    TImage *Image1;
    TPanel *Panel2;
    TLabel *Label5;
    TLabel *Label6;
    TTimer *Timer1;
    TLabel *Label1;
        TImage *Image2;
    void __fastcall Timer1Timer(TObject *Sender);
    void __fastcall FormClose(TObject *Sender, TCloseAction &Action);
private:	// User declarations
    void __fastcall CreateParams(TCreateParams &Params);

public:		// User declarations
    __fastcall TMEBS_Optics(TComponent* Owner);
};
//---------------------------------------------------------------------------
extern PACKAGE TMEBS_Optics *MEBS_Optics;
//---------------------------------------------------------------------------
#endif
