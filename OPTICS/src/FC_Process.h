//---------------------------------------------------------------------------

#ifndef FC_ProcessH
#define FC_ProcessH
//---------------------------------------------------------------------------
#include <Classes.hpp>
#include <Controls.hpp>
#include <StdCtrls.hpp>
#include <Forms.hpp>
//---------------------------------------------------------------------------
class TFCP_Form : public TForm
{
__published:	// IDE-managed Components
        TListBox *ListBox1;
private:	// User declarations
    void __fastcall CreateParams(TCreateParams &Params);
public:		// User declarations
        __fastcall TFCP_Form(TComponent* Owner);
};
//---------------------------------------------------------------------------
extern PACKAGE TFCP_Form *FCP_Form;
//---------------------------------------------------------------------------
#endif
