; MxScope Windows 离线安装包（Inno Setup 6）。
;
; 两种安装类型（[Types]）：
;   full  完整本地分析版：程序 + 快照 + 本地分析依赖（scanpy 等，可提交本地分析）
;   demo  演示版：程序 + 快照，**只读**（未选择本地分析依赖 → 安装末尾写
;         platform/demo.flag，启动器据此设 COSMX_READONLY=1，页面出现演示横幅）
;
; 打包素材由 _internal/build_win_payload.py 生成到 stage/：
;   stage/base/app  公共文件（应用 + 内置 Python 3.12 + Web 依赖 + 演示快照）
;   stage/extra     完整版增量（分析依赖，仅装到已选 analysis 组件时）
;
; 编译（ISCC 6.x）：
;   ISCC.exe MxScope.iss /DStageDir=<绝对路径>\stage /DAppVer=1.0.0 /O<输出目录>

#ifndef AppVer
  #define AppVer "1.0.0"
#endif
#ifndef IconFile
  #define IconFile "mxscope.ico"
#endif
#ifndef StageDir
  #define StageDir "..\..\_internal\_winbuild\stage"
#endif
#ifndef OutDir
  #define OutDir "..\..\dist\win"
#endif

#define MyAppName "MxScope"
#define MyAppPublisher "MxScope"
#define MyAppUrl "https://github.com/yjthu/MxScope"

[Setup]
AppId={{6F1C6C0B-3E9B-4B6F-9F5C-2C0B6E7A5D31}
AppName={#MyAppName}
AppVersion={#AppVer}
AppVerName={#MyAppName} {#AppVer}
AppPublisher={#MyAppPublisher}
AppPublisherURL={#MyAppUrl}
DefaultDirName={localappdata}\{#MyAppName}
DefaultGroupName={#MyAppName}
DisableProgramGroupPage=yes
; 升级安装时也允许改安装目录（Inno 默认 auto 检测到同 AppId 会直接跳过目录页）
DisableDirPage=no
; 只选安装类型（完整本地分析版 / 演示版），不再显示组件勾选列表：
; 不声明自定义类型时用户本来也不能改勾选，列表只会和「完整版」一样，徒增困惑。
AlwaysShowComponentsList=no
PrivilegesRequired=lowest
ArchitecturesAllowed=x64
ArchitecturesInstallIn64BitMode=x64
OutputDir={#OutDir}
OutputBaseFilename=MxScope-Setup-{#AppVer}
Compression=lzma2/max
SolidCompression=yes
WizardStyle=modern
AllowNoIcons=yes
UninstallDisplayName={#MyAppName} {#AppVer}
UninstallDisplayIcon={app}\mxscope.ico
; 卸载项：开始菜单「卸载 MxScope」+ Windows 设置 → 应用列表（HKCU，免管理员权限）
Uninstallable=yes
CreateUninstallRegKey=yes
SetupIconFile={#IconFile}
; 向导品牌图（替换 Inno 默认插图）：左侧紫色渐变横幅 + 右上角 MxScope 图标
WizardImageFile=wizard_image.bmp
WizardSmallImageFile=wizard_small.bmp
SetupLogging=yes
; 语言选择：英文（默认 Default.isl + 自定义文案）/ 简体中文（官方 isl 裁剪 + 自定义文案）
ShowLanguageDialog=yes

[Languages]
Name: "english"; MessagesFile: "English.isl"
Name: "chinesesimplified"; MessagesFile: "ChineseSimplified.isl"

[Types]
Name: "full"; Description: "{cm:TypeFull}"
Name: "demo"; Description: "{cm:TypeDemo}"

; 内部只有两个组件，用于条件安装与只读标记判定；不向用户展示勾选框。
; 类型选择就是全部交互：选「完整本地分析版」→ 装 analysis 依赖、不写只读标记；
; 选「演示版」→ 只装 core、写只读标记进入演示模式。脚本静默安装用 /TYPE=full 或 /TYPE=demo。
[Components]
Name: "core"; Description: "{cm:CompCore}"; Types: full demo; Flags: fixed
Name: "analysis"; Description: "{cm:CompAnalysis}"; Types: full

[Tasks]
Name: "desktopicon"; Description: "{cm:TaskDesktop}"; GroupDescription: "{cm:TaskGroupDesc}"

[InstallDelete]
; 旧版本可能是「演示版」：升级到完整版时旧的只读标记必须清掉，
; 否则即使选了本地分析依赖，旧 demo.flag 还在，启动后仍是只读（实测踩过）。
Type: files; Name: "{app}\platform\demo.flag"

[Files]
Source: "{#StageDir}\base\app\*"; DestDir: "{app}"; Components: core; Flags: ignoreversion recursesubdirs createallsubdirs
Source: "{#StageDir}\extra\*"; DestDir: "{app}"; Components: analysis; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
; 快捷方式用 runtime\pythonw.exe（GUI 子系统）直接启动启动器 + 子进程 CREATE_NO_WINDOW：
; 全程不弹黑框；带日志的控制台方式仍保留 Start_MxScope.bat / Stop_MxScope.bat 供排错。
Name: "{group}\{#MyAppName}"; Filename: "{app}\runtime\pythonw.exe"; Parameters: """{app}\platform\win\launcher.py"" start"; WorkingDir: "{app}"; Comment: "{cm:IconLaunch}"; IconFilename: "{app}\mxscope.ico"
Name: "{group}\{cm:IconStopName}"; Filename: "{app}\runtime\pythonw.exe"; Parameters: """{app}\platform\win\launcher.py"" stop"; WorkingDir: "{app}"; Comment: "{cm:IconStop}"
Name: "{group}\{cm:IconGuideName}"; Filename: "{app}\platform\快速上手指南.pdf"
Name: "{group}\{cm:IconGuideEnName}"; Filename: "{app}\platform\Quick_Start_Guide_en.pdf"
Name: "{group}\{cm:IconUninstallName}"; Filename: "{uninstallexe}"
Name: "{autodesktop}\{#MyAppName}"; Filename: "{app}\runtime\pythonw.exe"; Parameters: """{app}\platform\win\launcher.py"" start"; WorkingDir: "{app}"; Tasks: desktopicon; IconFilename: "{app}\mxscope.ico"

[Run]
Filename: "{app}\runtime\pythonw.exe"; Parameters: """{app}\platform\win\launcher.py"" start"; WorkingDir: "{app}"; Description: "{cm:RunLaunch}"; Flags: postinstall nowait skipifsilent

[UninstallDelete]
; 演示标记是安装时由 [Code] 写出的（不在 [Files] 清单里），卸载时手动清掉
Type: files; Name: "{app}\platform\demo.flag"

[Code]
// 演示版 = 未选择「本地分析依赖」组件；完整版 = 选了该组件（由 full / demo 类型决定）。
// 这样安装类型永远与 demo.flag 一致，不会出现「勾了全部分析依赖却变成只读演示版」。
procedure CurStepChanged(CurStep: TSetupStep);
var
  DemoFlag: String;
begin
  if CurStep = ssPostInstall then
  begin
    DemoFlag := ExpandConstant('{app}\platform\demo.flag');
    if WizardIsComponentSelected('analysis') then
    begin
      if FileExists(DemoFlag) then
        DeleteFile(DemoFlag);
    end
    else
      SaveStringToFile(DemoFlag, 'demo', False);
  end;
end;
