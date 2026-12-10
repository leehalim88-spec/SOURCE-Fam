//---------------------------------------------------------------------------

#ifndef InputEditH
#define InputEditH
//---------------------------------------------------------------------------
#include <Classes.hpp>
#include <Controls.hpp>
#include <StdCtrls.hpp>
#include <Forms.hpp>
#include <ComCtrls.hpp>
#include <Menus.hpp>
//---------------------------------------------------------------------------
class TEditForm : public TForm
{
__published:	// IDE-managed Components
        TRichEdit *RichEdit1;
        TPopupMenu *PopupMenu1;
        TMenuItem *Cut;
        TMenuItem *N1;
        TMenuItem *Copy;
        TMenuItem *Paste;
        TMenuItem *N3;
        TMenuItem *CloseItem;
        TMenuItem *N2;
        void __fastcall CutClick(TObject *Sender);
        void __fastcall CopyClick(TObject *Sender);
        void __fastcall PasteClick(TObject *Sender);
        void __fastcall RichEdit1KeyUp(TObject *Sender, WORD &Key,
          TShiftState Shift);
        void __fastcall CloseItemClick(TObject *Sender);
        void __fastcall RichEdit1KeyDown(TObject *Sender, WORD &Key,
          TShiftState Shift);
private:	// User declarations
public:		// User declarations
        __fastcall TEditForm(TComponent* Owner);
};
//---------------------------------------------------------------------------
extern PACKAGE TEditForm *EditForm;
//---------------------------------------------------------------------------
#endif
