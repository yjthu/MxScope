; MxScope cell segmentation patch (optional, not installed by default).
;
; Overlays an existing MxScope installation: torch CPU + cellpose + cpsam_v2 weights
; + latest launcher.py. Applies to the Full local analysis edition only; prompts when
; scanpy is missing.
;
; Build (ISCC 6.x):
;   ISCC.exe MxScope-SegPatch.iss /DStageDir=<abs path>\seg_stage /DAppVer=1.0.0 /O<out dir>
;
; The default install folder is read from the main program uninstall entry
; (HKCU ...\Uninstall\{MainAppId}_is1\InstallLocation); if absent it falls back to
; %LOCALAPPDATA%\MxScope. The folder page is always shown so users can change it.

#ifndef AppVer
  #define AppVer "0.0.0"
#endif
#ifndef StageDir
  #define StageDir "..\..\_internal\_winbuild\seg_stage"
#endif
#ifndef OutDir
  #define OutDir "..\..\dist\win"
#endif

#define MyAppName "MxScope Segmentation Patch"
#define MainAppId "{6F1C6C0B-3E9B-4B6F-9F5C-2C0B6E7A5D31}_is1"

[Setup]
AppId={{8C3E1D2A-7B64-4E1F-9A2D-5F0B1C7D9E30}
AppName={#MyAppName}
AppVersion={#AppVer}
AppVerName={#MyAppName} {#AppVer}
AppPublisher=MxScope
AppPublisherURL=https://github.com/yjthu/MxScope
DefaultDirName={code:GetMxScopeDir}
DisableDirPage=no
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
ArchitecturesAllowed=x64
ArchitecturesInstallIn64BitMode=x64
OutputDir={#OutDir}
OutputBaseFilename=MxScope-SegPatch-{#AppVer}
Compression=lzma2/max
SolidCompression=yes
WizardStyle=modern
UninstallDisplayName={#MyAppName} {#AppVer}
UninstallDisplayIcon={app}\mxscope.ico
SetupIconFile=mxscope.ico
WizardImageFile=wizard_image.bmp
WizardSmallImageFile=wizard_small.bmp

[Types]
Name: "patch"; Description: "Cell segmentation patch (torch CPU + Cellpose-SAM + weights)"; Flags: iscustom

[Files]
Source: "{#StageDir}\app\runtime\*"; DestDir: "{app}\runtime"; Flags: ignoreversion recursesubdirs createallsubdirs
Source: "{#StageDir}\app\models\*"; DestDir: "{app}\models"; Flags: ignoreversion recursesubdirs createallsubdirs nocompression
Source: "{#StageDir}\app\platform\win\launcher.py"; DestDir: "{app}\platform\win"; Flags: ignoreversion
Source: "{#StageDir}\app\mxscope.ico"; DestDir: "{app}"; Flags: ignoreversion
Source: "{#StageDir}\app\platform\remote_scripts\segment_mosaiik.py"; DestDir: "{app}\platform\remote_scripts"; Flags: ignoreversion

[Code]
function GetMxScopeDir(Param: String): String;
var
  d: String;
begin
  if RegQueryStringValue(HKCU, 'Software\Microsoft\Windows\CurrentVersion\Uninstall\{#MainAppId}', 'InstallLocation', d) then
    Result := d
  else
    Result := ExpandConstant('{localappdata}\MxScope');
end;

function NextButtonClick(CurPageID: Integer): Boolean;
var
  d: String;
begin
  Result := True;
  if CurPageID = wpSelectDir then
  begin
    d := AddBackslash(WizardForm.DirEdit.Text);
    if not FileExists(d + 'platform\win\launcher.py') then
    begin
      MsgBox('No MxScope installation found in this folder (missing platform\win\launcher.py).' + #13#10 +
             'Select the folder where MxScope is installed, or install the main program first.', mbError, MB_OK);
      Result := False;
      Exit;
    end;
    if not DirExists(d + 'runtime\Lib\site-packages\scanpy') then
    begin
      if MsgBox('Full local analysis edition not detected (scanpy not found).' + #13#10 +
                'This segmentation patch applies only to the Full local analysis edition; ' +
                'upgrade the Demo edition to Full first.' + #13#10 +
                'Continue the installation anyway?', mbConfirmation, MB_YESNO) <> IDYES then
        Result := False;
    end;
  end;
end;
