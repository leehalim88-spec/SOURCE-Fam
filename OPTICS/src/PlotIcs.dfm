object IcsForm: TIcsForm
  Left = 311
  Top = 219
  BorderStyle = bsDialog
  Caption = 'Plotting Conditions Data'
  ClientHeight = 320
  ClientWidth = 516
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
  object Panel1: TPanel
    Left = 0
    Top = 0
    Width = 515
    Height = 318
    BevelOuter = bvLowered
    TabOrder = 0
    object Label1: TLabel
      Left = 8
      Top = 11
      Width = 54
      Height = 13
      Caption = 'Diagram of '
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label2: TLabel
      Left = 8
      Top = 35
      Width = 78
      Height = 13
      Caption = 'Type of Diagram'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label4: TLabel
      Left = 8
      Top = 116
      Width = 153
      Height = 13
      Caption = 'Beam Half Angle at Image Plane'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label3: TLabel
      Left = 8
      Top = 61
      Width = 61
      Height = 13
      Caption = 'Beam Shape'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label5: TLabel
      Left = 8
      Top = 87
      Width = 124
      Height = 13
      Caption = 'Beam Size at Image Plane'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label6: TLabel
      Left = 8
      Top = 204
      Width = 71
      Height = 13
      Caption = 'Main Field Size'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label7: TLabel
      Left = 8
      Top = 225
      Width = 67
      Height = 13
      Caption = 'Sub Field Size'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label8: TLabel
      Left = 8
      Top = 247
      Width = 83
      Height = 13
      Caption = 'Tertiary Field Size'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label9: TLabel
      Left = 223
      Top = 116
      Width = 29
      Height = 13
      Caption = '(mrad)'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label10: TLabel
      Left = 272
      Top = 87
      Width = 20
      Height = 13
      Caption = '(um)'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label11: TLabel
      Left = 272
      Top = 204
      Width = 20
      Height = 13
      Caption = '(um)'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label12: TLabel
      Left = 272
      Top = 225
      Width = 20
      Height = 13
      Caption = '(um)'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label13: TLabel
      Left = 272
      Top = 247
      Width = 20
      Height = 13
      Caption = '(um)'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label14: TLabel
      Left = 321
      Top = 13
      Width = 106
      Height = 13
      Caption = 'Number of Beam Grids'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label15: TLabel
      Left = 321
      Top = 37
      Width = 101
      Height = 13
      Caption = 'Number of Field Grids'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label16: TLabel
      Left = 321
      Top = 62
      Width = 93
      Height = 13
      Caption = 'Number of Energies'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label17: TLabel
      Left = 109
      Top = 288
      Width = 78
      Height = 13
      Caption = 'Aberration Scale'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      Visible = False
    end
    object Label19: TLabel
      Left = 272
      Top = 288
      Width = 20
      Height = 13
      Caption = '(um)'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      Visible = False
    end
    object Label20: TLabel
      Left = 9
      Top = 141
      Width = 70
      Height = 13
      Caption = 'Energy Spread'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label21: TLabel
      Left = 224
      Top = 141
      Width = 19
      Height = 13
      Caption = '(eV)'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label22: TLabel
      Left = 321
      Top = 98
      Width = 92
      Height = 13
      Caption = 'Number of Particles'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      Visible = False
    end
    object Label23: TLabel
      Left = 321
      Top = 122
      Width = 72
      Height = 13
      Caption = 'Number of Bins'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      Visible = False
    end
    object Label24: TLabel
      Left = 9
      Top = 166
      Width = 85
      Height = 13
      Caption = 'Defocus Distance'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object Label26: TLabel
      Left = 224
      Top = 165
      Width = 20
      Height = 13
      Caption = '(um)'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
    end
    object ComboBox1: TComboBox
      Left = 103
      Top = 9
      Width = 119
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ItemHeight = 13
      ParentFont = False
      TabOrder = 0
      OnClick = ComboBox1Click
      Items.Strings = (
        'Aberration Spots'
        'Current Density Contours')
    end
    object ComboBox2: TComboBox
      Left = 103
      Top = 34
      Width = 119
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ItemHeight = 13
      ParentFont = False
      TabOrder = 1
      OnClick = ComboBox2Click
      Items.Strings = (
        'Axial')
    end
    object ComboBox3: TComboBox
      Left = 103
      Top = 59
      Width = 119
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ItemHeight = 13
      ParentFont = False
      TabOrder = 2
      OnClick = ComboBox3Click
      Items.Strings = (
        'Round'
        'Square')
    end
    object Edit1: TEdit
      Left = 167
      Top = 112
      Width = 50
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      TabOrder = 3
      OnKeyDown = Edit1KeyDown
    end
    object Edit7: TEdit
      Left = 218
      Top = 223
      Width = 50
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      TabOrder = 4
      OnKeyDown = Edit7KeyDown
    end
    object Edit6: TEdit
      Left = 167
      Top = 223
      Width = 50
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      TabOrder = 5
      OnKeyDown = Edit6KeyDown
    end
    object Edit9: TEdit
      Left = 218
      Top = 244
      Width = 50
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      TabOrder = 6
      OnKeyDown = Edit9KeyDown
    end
    object Edit8: TEdit
      Left = 167
      Top = 244
      Width = 50
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      TabOrder = 7
      OnKeyDown = Edit8KeyDown
    end
    object Edit2: TEdit
      Left = 167
      Top = 85
      Width = 50
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      TabOrder = 8
      OnKeyDown = Edit2KeyDown
    end
    object Edit3: TEdit
      Left = 218
      Top = 85
      Width = 50
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      TabOrder = 9
      OnKeyDown = Edit3KeyDown
    end
    object Button1: TButton
      Left = 413
      Top = 252
      Width = 75
      Height = 25
      Caption = 'Plot'
      TabOrder = 10
      OnClick = Button1Click
    end
    object Edit10: TEdit
      Left = 435
      Top = 9
      Width = 22
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      ReadOnly = True
      TabOrder = 11
      Text = '5'
    end
    object Edit11: TEdit
      Left = 435
      Top = 34
      Width = 22
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      ReadOnly = True
      TabOrder = 12
      Text = '5'
    end
    object Edit12: TEdit
      Left = 435
      Top = 59
      Width = 22
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      ReadOnly = True
      TabOrder = 13
      Text = '3'
    end
    object CheckBox1: TCheckBox
      Left = 9
      Top = 287
      Width = 97
      Height = 17
      Caption = 'Auto Scale'
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      TabOrder = 14
      OnClick = CheckBox1Click
    end
    object Edit13: TEdit
      Left = 219
      Top = 284
      Width = 50
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      TabOrder = 15
      Visible = False
      OnKeyDown = Edit13KeyDown
    end
    object UpDown1: TUpDown
      Left = 457
      Top = 9
      Width = 16
      Height = 21
      Associate = Edit10
      Min = 3
      Max = 7
      Position = 5
      TabOrder = 16
      Wrap = False
    end
    object UpDown2: TUpDown
      Left = 457
      Top = 34
      Width = 16
      Height = 21
      Associate = Edit11
      Min = 3
      Max = 7
      Position = 5
      TabOrder = 17
      Wrap = False
    end
    object UpDown3: TUpDown
      Left = 457
      Top = 59
      Width = 16
      Height = 21
      Associate = Edit12
      Min = 3
      Max = 7
      Position = 3
      TabOrder = 18
      Wrap = False
    end
    object Edit14: TEdit
      Left = 167
      Top = 137
      Width = 50
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      TabOrder = 19
      OnKeyDown = Edit14KeyDown
    end
    object Edit4: TEdit
      Left = 167
      Top = 202
      Width = 50
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      TabOrder = 20
      OnKeyDown = Edit4KeyDown
    end
    object Edit5: TEdit
      Left = 218
      Top = 202
      Width = 50
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      TabOrder = 21
      OnKeyDown = Edit5KeyDown
    end
    object Edit15: TEdit
      Left = 436
      Top = 97
      Width = 50
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      TabOrder = 22
      Visible = False
      OnKeyDown = Edit15KeyDown
    end
    object Edit16: TEdit
      Left = 436
      Top = 118
      Width = 50
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      TabOrder = 23
      Visible = False
      OnKeyDown = Edit16KeyDown
    end
    object Edit17: TEdit
      Left = 167
      Top = 162
      Width = 50
      Height = 21
      Font.Charset = DEFAULT_CHARSET
      Font.Color = clWindowText
      Font.Height = -11
      Font.Name = 'MS Sans Serif'
      Font.Style = []
      ParentFont = False
      TabOrder = 24
      OnKeyDown = Edit17KeyDown
    end
    object CloseButton: TButton
      Left = 413
      Top = 288
      Width = 75
      Height = 25
      Caption = 'Close'
      TabOrder = 25
      OnClick = CloseButtonClick
    end
  end
end
