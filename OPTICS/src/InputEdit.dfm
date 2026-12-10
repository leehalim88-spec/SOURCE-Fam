object EditForm: TEditForm
  Left = 234
  Top = 114
  Width = 696
  Height = 480
  Color = clBtnFace
  Font.Charset = DEFAULT_CHARSET
  Font.Color = clWindowText
  Font.Height = -11
  Font.Name = 'MS Sans Serif'
  Font.Style = []
  OldCreateOrder = False
  Position = poScreenCenter
  WindowState = wsMaximized
  PixelsPerInch = 96
  TextHeight = 13
  object RichEdit1: TRichEdit
    Left = 0
    Top = 0
    Width = 688
    Height = 446
    Align = alClient
    Font.Charset = DEFAULT_CHARSET
    Font.Color = clWindowText
    Font.Height = -12
    Font.Name = 'Courier New'
    Font.Style = []
    ParentFont = False
    PopupMenu = PopupMenu1
    ScrollBars = ssBoth
    TabOrder = 0
    WantTabs = True
    WordWrap = False
    OnKeyDown = RichEdit1KeyDown
    OnKeyUp = RichEdit1KeyUp
  end
  object PopupMenu1: TPopupMenu
    Left = 72
    Top = 392
    object Cut: TMenuItem
      Caption = 'Cut'
      ShortCut = 16472
      OnClick = CutClick
    end
    object N1: TMenuItem
      Caption = '-'
    end
    object Copy: TMenuItem
      Caption = 'Copy'
      ShortCut = 16451
      OnClick = CopyClick
    end
    object N2: TMenuItem
      Caption = '-'
    end
    object Paste: TMenuItem
      Caption = 'Paste'
      Enabled = False
      ShortCut = 16470
      OnClick = PasteClick
    end
    object N3: TMenuItem
      Caption = '-'
    end
    object CloseItem: TMenuItem
      Caption = 'Close'
      ShortCut = 16471
      OnClick = CloseItemClick
    end
  end
end
