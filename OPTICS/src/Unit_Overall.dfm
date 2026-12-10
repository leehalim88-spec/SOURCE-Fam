object UnitOverall_Form: TUnitOverall_Form
  Left = 324
  Top = 242
  BorderIcons = [biSystemMenu]
  BorderStyle = bsDialog
  BorderWidth = 2
  Caption = 'UnitOverall_Form'
  ClientHeight = 120
  ClientWidth = 326
  Color = clBtnFace
  Font.Charset = DEFAULT_CHARSET
  Font.Color = clWindowText
  Font.Height = -11
  Font.Name = 'MS Sans Serif'
  Font.Style = []
  OldCreateOrder = False
  PixelsPerInch = 96
  TextHeight = 13
  object Unit_RadioButton: TRadioButton
    Left = 32
    Top = 24
    Width = 113
    Height = 17
    Caption = 'Show Unit Potential'
    Checked = True
    TabOrder = 0
    TabStop = True
    OnClick = Unit_RadioButtonClick
  end
  object Overall_RadioButton: TRadioButton
    Left = 32
    Top = 56
    Width = 134
    Height = 17
    Caption = 'Show Overall  Potential'
    TabOrder = 1
    OnClick = Overall_RadioButtonClick
  end
  object OK_Button: TButton
    Left = 65
    Top = 88
    Width = 75
    Height = 25
    Caption = 'OK'
    TabOrder = 2
    OnClick = OK_ButtonClick
  end
  object Cancel_Button: TButton
    Left = 189
    Top = 88
    Width = 75
    Height = 25
    Caption = 'Cancel'
    TabOrder = 3
    OnClick = Cancel_ButtonClick
  end
end
