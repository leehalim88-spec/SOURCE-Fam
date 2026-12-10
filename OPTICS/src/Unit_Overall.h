//---------------------------------------------------------------------------

#ifndef Unit_OverallH
#define Unit_OverallH
//---------------------------------------------------------------------------
#include <Classes.hpp>
#include <Controls.hpp>
#include <StdCtrls.hpp>
#include <Forms.hpp>
//---------------------------------------------------------------------------
class TUnitOverall_Form : public TForm
{
__published:	// IDE-managed Components
        TRadioButton *Unit_RadioButton;
        TRadioButton *Overall_RadioButton;
        TButton *OK_Button;
        TButton *Cancel_Button;
        void __fastcall Unit_RadioButtonClick(TObject *Sender);
        void __fastcall Overall_RadioButtonClick(TObject *Sender);
        void __fastcall OK_ButtonClick(TObject *Sender);
        void __fastcall Cancel_ButtonClick(TObject *Sender);
private:	// User declarations
    void __fastcall CreateParams(TCreateParams &Params);
public:		// User declarations
        __fastcall TUnitOverall_Form(TComponent* Owner);
};
//---------------------------------------------------------------------------
extern PACKAGE TUnitOverall_Form *UnitOverall_Form;
//---------------------------------------------------------------------------
#endif
