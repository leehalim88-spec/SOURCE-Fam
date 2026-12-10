object ResetPicture: TResetPicture
  Left = 271
  Top = 260
  BorderIcons = [biSystemMenu]
  BorderStyle = bsSingle
  Caption = 'Reset Picture'
  ClientHeight = 163
  ClientWidth = 395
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
  OnActivate = FormActivate
  PixelsPerInch = 96
  TextHeight = 13
  object Label1: TLabel
    Left = 13
    Top = 60
    Width = 141
    Height = 13
    Caption = 'Minimum value of function      '
    Font.Charset = DEFAULT_CHARSET
    Font.Color = clWindowText
    Font.Height = -11
    Font.Name = 'MS Sans Serif'
    Font.Style = []
    ParentFont = False
  end
  object Label2: TLabel
    Left = 13
    Top = 82
    Width = 141
    Height = 13
    Caption = 'Maximum value of function     '
    Font.Charset = DEFAULT_CHARSET
    Font.Color = clWindowText
    Font.Height = -11
    Font.Name = 'MS Sans Serif'
    Font.Style = []
    ParentFont = False
  end
  object Label3: TLabel
    Left = 199
    Top = 12
    Width = 41
    Height = 13
    Caption = 'Minimum'
    Font.Charset = DEFAULT_CHARSET
    Font.Color = clWindowText
    Font.Height = -11
    Font.Name = 'MS Sans Serif'
    Font.Style = []
    ParentFont = False
  end
  object Label4: TLabel
    Left = 293
    Top = 12
    Width = 44
    Height = 13
    Caption = 'Maximum'
    Font.Charset = DEFAULT_CHARSET
    Font.Color = clWindowText
    Font.Height = -11
    Font.Name = 'MS Sans Serif'
    Font.Style = []
    ParentFont = False
  end
  object Label5: TLabel
    Left = 13
    Top = 38
    Width = 120
    Height = 13
    Caption = 'Axial coordinates (mm)     '
    Font.Charset = DEFAULT_CHARSET
    Font.Color = clWindowText
    Font.Height = -11
    Font.Name = 'MS Sans Serif'
    Font.Style = []
    ParentFont = False
  end
  object Edit1: TEdit
    Left = 178
    Top = 58
    Width = 100
    Height = 21
    TabOrder = 0
    OnKeyDown = Edit1KeyDown
  end
  object Edit2: TEdit
    Left = 276
    Top = 58
    Width = 100
    Height = 21
    TabOrder = 1
    OnKeyDown = Edit2KeyDown
  end
  object Button1: TButton
    Left = 177
    Top = 127
    Width = 75
    Height = 25
    Caption = 'Apply'
    TabOrder = 2
    OnClick = Button1Click
  end
  object Button2: TButton
    Left = 301
    Top = 127
    Width = 75
    Height = 25
    Caption = 'OK'
    TabOrder = 3
    OnClick = Button2Click
  end
  object Edit3: TEdit
    Left = 178
    Top = 79
    Width = 100
    Height = 21
    TabOrder = 4
    OnKeyDown = Edit3KeyDown
  end
  object Edit4: TEdit
    Left = 276
    Top = 79
    Width = 100
    Height = 21
    TabOrder = 5
    OnKeyDown = Edit4KeyDown
  end
  object Edit5: TEdit
    Left = 178
    Top = 36
    Width = 100
    Height = 21
    TabOrder = 6
    OnKeyDown = Edit1KeyDown
  end
  object Edit6: TEdit
    Left = 276
    Top = 36
    Width = 100
    Height = 21
    TabOrder = 7
    OnKeyDown = Edit3KeyDown
  end
  object Button3: TButton
    Left = 15
    Top = 127
    Width = 75
    Height = 25
    Caption = 'Default'
    TabOrder = 8
    OnClick = Button3Click
  end
end
