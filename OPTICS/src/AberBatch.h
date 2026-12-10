//---------------------------------------------------------------------------

#ifndef AberBatchH
#define AberBatchH
//---------------------------------------------------------------------------
#include <Classes.hpp>
#include <Controls.hpp>
#include <StdCtrls.hpp>
#include <Forms.hpp>
#include <Dialogs.hpp>
//---------------------------------------------------------------------------
class TAberBatch_Form : public TForm
{
__published:	// IDE-managed Components
        TListBox *AberBatch_ListBox;
        TButton *AddColumn_Button;
        TButton *Run_Button;
        TButton *Close_Button;
        TOpenDialog *AberBatch_OpenDialog;
        TLabel *Label1;
        TButton *RemoveColumn_Button;
        TButton *ClearAll_Button;
        TButton *Check_Button;
        void __fastcall AddColumn_ButtonClick(TObject *Sender);
        void __fastcall Run_ButtonClick(TObject *Sender);
        void __fastcall Close_ButtonClick(TObject *Sender);
        void __fastcall RemoveColumn_ButtonClick(TObject *Sender);
        void __fastcall ClearAll_ButtonClick(TObject *Sender);
        void __fastcall Check_ButtonClick(TObject *Sender);
        void __fastcall FormClose(TObject *Sender, TCloseAction &Action);
private:	// User declarations
public:		// User declarations
        int RunClick;
        __fastcall TAberBatch_Form(TComponent* Owner);
};
//---------------------------------------------------------------------------
extern PACKAGE TAberBatch_Form *AberBatch_Form;
//---------------------------------------------------------------------------
#endif
