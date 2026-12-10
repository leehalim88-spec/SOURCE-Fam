object AberBatch_Form: TAberBatch_Form
  Left = 164
  Top = 150
  BorderIcons = [biSystemMenu]
  BorderStyle = bsSingle
  Caption = 'Optics 2.0 - Aberration Computation (Batch Job Mode)'
  ClientHeight = 303
  ClientWidth = 670
  Color = clBtnFace
  Font.Charset = DEFAULT_CHARSET
  Font.Color = clWindowText
  Font.Height = -11
  Font.Name = 'MS Sans Serif'
  Font.Style = []
  Icon.Data = {
    0000010001002020100000000000E80200001600000028000000200000004000
    0000010004000000000080020000000000000000000000000000000000000000
    0000000080000080000000808000800000008000800080800000C0C0C0008080
    80000000FF0000FF000000FFFF00FF000000FF00FF00FFFF0000FFFFFF009999
    99999999999999999999999999999FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF99FFF
    FFFFFFFFFFFFFFFFFFFFFFFFFFF99FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF99FFF
    FFFFFFFFFFFFFFFFFFFFFFFFFFF99FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF99FFF
    FFFFFFFFFFFFFFFFFCFFFFFFFFF99FFFFFFFFFFFFFFFFFFFFCFFFFFFFFF99FFF
    FFFFFFFFFCFFCCCCCCFFFFFFFFF99FFFFFFFFFFCCCCCCCCCCCCFCFCFFFF99FFF
    FFFFFFFCFCCCFFCCCCFFFFFFFFF99FFFFFFCCCCCCCCCCCCCCCCCFCFFFFF99FFF
    FFFCFCCCCCCCCCCCCCCFFFFFFFF99FFFFFFFFCCCCCCCCCFCCCFCFFCFFFF99FFF
    FFFFCCCCCCCCCCCCCCCFFCFCFFF99FFFFFCFCCCCCCCCCCCCCCFCFCFFFFF99FFF
    FFFCFCCCCCCCCCCCCCCCCFFFFCF99FFFCFFFFCFCCCCCCCCCCCCFCFFFFFF99FFF
    FFCFFFCCCCCCCCCCCCCCFFFFFFF99FFFFFFFCCCCCCCCCCCCCCFCFCFFFFF99FFF
    FFFFCCCFCCCCCCCCCCCFCFFFFFF99FFFFFCFCFCCCCCCCCCCFCFFFFFFFFF99FFF
    FFCCCFCCCCCCCCFCFFFFFFFFFFF99FFFFFFFCFCCCFCCCFFFFFFFFFFFFFF99FFF
    FFFFFFCFFFFFFFFFFFFFFFFFFFF99FFFFFFFFFCFFFFFFFFFFFFFFFFFFFF99FFF
    FFFFFFFFFFFFFFFFFFFFFFFFFFF99FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF99FFF
    FFFFFFFFFFFFFFFFFFFFFFFFFFF99FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF99FFF
    FFFFFFFFFFFFFFFFFFFFFFFFFFF9999999999999999999999999999999990000
    0000000000000000000000000000000000000000000000000000000000000000
    0000000000000000000000000000000000000000000000000000000000000000
    0000000000000000000000000000000000000000000000000000000000000000
    000000000000000000000000000000000000000000000000000000000000}
  OldCreateOrder = False
  Position = poScreenCenter
  OnClose = FormClose
  PixelsPerInch = 96
  TextHeight = 13
  object Label1: TLabel
    Left = 7
    Top = 5
    Width = 140
    Height = 13
    Caption = 'Input Files for Batch Job'
    Font.Charset = DEFAULT_CHARSET
    Font.Color = clWindowText
    Font.Height = -11
    Font.Name = 'MS Sans Serif'
    Font.Style = [fsBold]
    ParentFont = False
  end
  object AberBatch_ListBox: TListBox
    Left = 4
    Top = 24
    Width = 509
    Height = 272
    ItemHeight = 13
    TabOrder = 0
  end
  object AddColumn_Button: TButton
    Left = 523
    Top = 24
    Width = 137
    Height = 25
    Caption = 'Add Column'
    TabOrder = 1
    OnClick = AddColumn_ButtonClick
  end
  object Run_Button: TButton
    Left = 585
    Top = 211
    Width = 75
    Height = 25
    Caption = 'Start'
    Enabled = False
    TabOrder = 2
    OnClick = Run_ButtonClick
  end
  object Close_Button: TButton
    Left = 585
    Top = 259
    Width = 75
    Height = 25
    Caption = 'Close'
    TabOrder = 3
    OnClick = Close_ButtonClick
  end
  object RemoveColumn_Button: TButton
    Left = 523
    Top = 61
    Width = 137
    Height = 25
    Caption = 'Remove Column'
    TabOrder = 4
    OnClick = RemoveColumn_ButtonClick
  end
  object ClearAll_Button: TButton
    Left = 523
    Top = 98
    Width = 137
    Height = 25
    Caption = 'Clear All Columns'
    TabOrder = 5
    OnClick = ClearAll_ButtonClick
  end
  object Check_Button: TButton
    Left = 586
    Top = 165
    Width = 75
    Height = 25
    Caption = 'Data Check'
    TabOrder = 6
    OnClick = Check_ButtonClick
  end
  object AberBatch_OpenDialog: TOpenDialog
    Filter = 'Input Data Files (*.dat; *.DAT)|*.dat; *.DAT'
    Options = [ofHideReadOnly, ofAllowMultiSelect, ofEnableSizing]
    Left = 540
    Top = 269
  end
end
