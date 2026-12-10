//---------------------------------------------------------------------------
#ifndef IntImageH
#define IntImageH

#include <Classes.hpp>
#include <Controls.hpp>
#include <StdCtrls.hpp>
#include <Forms.hpp>
#include <Buttons.hpp>
#include <ExtCtrls.hpp>

class TNewImageForm : public TForm
{
    private:
        TLabel    *L_Image, *L_ImageBox;
        TComboBox *ImageBox;
        TEdit     *E_Image[21];
        TButton   *OKButton;
        void __fastcall OKButtonClick(TObject *Sender);

    public:
        virtual __fastcall TNewImageForm(TComponent* Owner, int Count);
        void __fastcall ImageBoxClick(TObject * Sender);
};
//---------------------------------------------------------------------------
extern PACKAGE TNewImageForm *IntImageForm;
//---------------------------------------------------------------------------
#endif
