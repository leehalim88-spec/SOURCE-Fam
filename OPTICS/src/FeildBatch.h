//---------------------------------------------------------------------------

#ifndef FeildBatchH
#define FeildBatchH
//---------------------------------------------------------------------------
#include <Classes.hpp>
#include <Controls.hpp>
#include <StdCtrls.hpp>
#include <Forms.hpp>
#include <Dialogs.hpp>
//---------------------------------------------------------------------------
class TFieldBatch_Form : public TForm
{
__published:	// IDE-managed Components
        TListBox *FieldBatch_ListBox;
        TButton *AddElement_Button;
        TButton *Run_Button;
        TButton *Close_Button;
        TOpenDialog *FieldBatch_OpenDialog;
        TLabel *Label1;
        TButton *RemoveElement_Button;
        TButton *ClearAll_Button;
        TButton *Check_Button;
        void __fastcall AddElement_ButtonClick(TObject *Sender);
        void __fastcall Run_ButtonClick(TObject *Sender);
        void __fastcall Close_ButtonClick(TObject *Sender);
        void __fastcall RemoveElement_ButtonClick(TObject *Sender);
        void __fastcall ClearAll_ButtonClick(TObject *Sender);
        void __fastcall Check_ButtonClick(TObject *Sender);
        void __fastcall FormClose(TObject *Sender, TCloseAction &Action);
private:	// User declarations
public:		// User declarations
        __fastcall TFieldBatch_Form(TComponent* Owner);
};
//---------------------------------------------------------------------------
extern PACKAGE TFieldBatch_Form *FieldBatch_Form;
//---------------------------------------------------------------------------
#endif
