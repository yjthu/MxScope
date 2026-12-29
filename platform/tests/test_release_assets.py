"""发布物自检：许可文件、数据署名与安装时的许可确认。

开源许可（GPL-3.0-or-later）、数据来源与第三方声明是发布硬要求——文件漏打包、
安装脚本不再提示，都会让「开源 + 可选商业许可/服务」和 CC-BY 署名变成一句
没人看到的说明。这里只做静态校验。
"""
from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RELEASE = ROOT / "release"
REPO = ROOT.parent          # 许可文件的正本在仓库根（GitHub 只认根目录 LICENSE）


def _doc(*candidates: str) -> Path:
    """定位一份发布文档：仓库里在 platform/release/，打包后位于安装包根目录。

    同一份文件两种布局位置不同（安装脚本还会改名），所以按候选名 × 候选目录找，
    这样仓库里和装好的包里跑同一份测试都能通过。
    """
    for rel in candidates:
        for base in (RELEASE, REPO):
            p = base / rel
            if p.is_file():
                return p
    raise AssertionError(f"找不到发布文档：{candidates}")


def test_license_documents_exist() -> None:
    for name in ("NOTICE.md", "LICENSE", "LICENSE.en", "LICENSE-COMMERCIAL.md",
                 "LICENSE-COMMERCIAL.en.md", "THIRD-PARTY.md", "DATA-SOURCES.md"):
        p = REPO / name
        assert p.is_file(), f"缺少发布文档 {name}（应放在仓库根）"
        assert p.stat().st_size > 500, f"{name} 内容过短，像占位文件"


def test_license_covers_open_source_and_commercial_option() -> None:
    # LICENSE 本体是 GPL-3.0 正式文本（全文）
    text = (REPO / "LICENSE").read_text(encoding="utf-8")
    assert "GNU GENERAL PUBLIC LICENSE" in text and "Version 3" in text
    assert "Free Software Foundation" in text
    # 中文正本声明：开源许可 + 商业选项 + 署名 + 不担保 + 数据 CC-BY
    notice = (REPO / "NOTICE.md").read_text(encoding="utf-8")
    for kw in ("GPL-3.0-or-later", "商业", "署名", "无担保", "CC-BY"):
        assert kw in notice, f"NOTICE.md 缺少关键条款关键词：{kw}"
    commercial = (REPO / "LICENSE-COMMERCIAL.md").read_text(encoding="utf-8")
    for kw in ("授权形态", "机器", "支持", "可选"):
        assert kw in commercial, f"商业许可缺少：{kw}"
    # 英文版必须真的存在且是英文（不能只是把中文文件复制一份改名）
    en = (REPO / "LICENSE.en").read_text(encoding="utf-8")
    assert "GPL-3.0-or-later" in en and "Commercial" in en
    assert not any("\u4e00" <= ch <= "\u9fff" for ch in en), "LICENSE.en 里混进了中文"
    en_c = (REPO / "LICENSE-COMMERCIAL.en.md").read_text(encoding="utf-8")
    assert "Node-locked" in en_c and "Machine binding" in en_c


def test_installers_ask_for_license_acceptance() -> None:
    sh = _doc("install.sh").read_text(encoding="utf-8")
    assert "--accept-license" in sh, "install.sh 没有提供非交互接受许可的开关"
    assert "read -r answer" in sh, "install.sh 交互安装时没有确认步骤"
    bat = _doc("安装_Windows.bat", "install-windows.bat").read_text(encoding="utf-8")
    assert "--accept-license" in bat, "Windows 安装脚本没有提供接受许可的开关"
    assert "set /p ACCEPT" in bat, "Windows 安装脚本没有确认步骤"


def test_packager_ships_license_files() -> None:
    src = (ROOT / "scripts" / "make_release.py").read_text(encoding="utf-8")
    for name in ("NOTICE.md", "LICENSE", "LICENSE.en", "LICENSE-COMMERCIAL.md",
                 "LICENSE-COMMERCIAL.en.md", "THIRD-PARTY.md", "DATA-SOURCES.md",
                 "README.md", "README.en.md"):
        assert f'"{name}"' in src, f"打包脚本没有把 {name} 复制进安装包"


def test_readme_has_english_version() -> None:
    """README 必须中英各一份，且英文版不能是中文文件的副本。"""
    en = _doc("README.en.md")
    text = en.read_text(encoding="utf-8")
    for kw in ("Install", "Linux", "Windows", "License", "Troubleshooting"):
        assert kw in text, f"README.en.md 缺少章节：{kw}"
    # 文档里必须照抄三个 Windows 批处理的真实文件名（它们是中文名），
    # 校验前先把这些文件名剔掉，剩下的正文里不该再有中文
    for name in ("安装_Windows.bat", "启动_Windows.bat", "停止_Windows.bat"):
        text = text.replace(name, "")
    assert not any("\u4e00" <= ch <= "\u9fff" for ch in text), "README.en.md 里混进了中文"
    zh = _doc("README.md").read_text(encoding="utf-8")
    assert "README.en.md" in zh, "中文 README 没有指向英文版"


def test_readme_states_open_source_and_commercial_option() -> None:
    text = _doc("README.md").read_text(encoding="utf-8")
    assert "GPL-3.0-or-later" in text, "README 未说明开源许可"
    assert "商业收费" in text and "可选" in text, "README 未说明商业许可/服务是可选付费"
    assert "--accept-license" in text, "README 未说明自动化安装如何接受许可"


def test_windows_installer_is_bilingual() -> None:
    """Windows 安装器必须中英文都能用：语言选择 + 两套文案 + 英文启停脚本别名。"""
    win = REPO / "deploy" / "windows" if (REPO / "deploy" / "windows").is_dir() \
        else ROOT / "deploy" / "windows"
    iss = (win / "MxScope.iss").read_text(encoding="utf-8-sig")
    assert "Name: \"english\"" in iss and "Name: \"chinesesimplified\"" in iss, \
        "MxScope.iss 缺少中英文语言入口"
    # Windows 安装向导与安装包都要用 MxScope 品牌图，不能落回 Inno 默认图标/插图
    assert "WizardImageFile=wizard_image.bmp" in iss
    assert "WizardSmallImageFile=wizard_small.bmp" in iss
    assert (win / "wizard_image.bmp").is_file() and (win / "wizard_small.bmp").is_file()
    # ico 的小尺寸帧必须是 BMP/DIB（全 PNG 帧在部分 Shell 表面会回落默认图标）
    ico = (win / "mxscope.ico").read_bytes()
    n = int.from_bytes(ico[4:6], "little")
    for i in range(n):
        e = ico[6 + 16 * i: 6 + 16 * (i + 1)]
        w = e[0] or 256
        off = int.from_bytes(e[12:16], "little")
        if w < 256:
            assert ico[off:off + 2] != b"\x89P", f"ico {w}px 帧仍是 PNG 压缩"
    assert "{cm:TypeFull}" in iss and "{cm:RunLaunch}" in iss
    en = (win / "English.isl").read_text(encoding="utf-8-sig")
    zh = (win / "ChineseSimplified.isl").read_text(encoding="utf-8-sig")
    assert "TypeFull=Full local analysis edition" in en and "RunLaunch=" in en
    assert "TypeFull=完整本地分析版" in zh and "RunLaunch=" in zh
    assert not any("\u4e00" <= ch <= "\u9fff" for ch in en), "English.isl 混入中文"
    # 语言选择对话框（选语言之前显示）统一英文：两套 isl 都写英文，中文由选定语言后的向导承接
    for isl in (en, zh):
        assert "SelectLanguageTitle=Select Setup Language" in isl
        assert "SelectLanguageLabel=Select the language to use during the installation." in isl
    assert "Start_MxScope.bat" in iss and "Stop_MxScope.bat" in iss
    payload = (ROOT / "scripts" / "build_win_payload.py").read_text(encoding="utf-8")
    assert "Start_MxScope.bat" in payload and "Stop_MxScope.bat" in payload
    # 嵌入式运行时隔离路径必须包含 code/ 与 remote_scripts/，否则本地分析脚本
    # 无法 import 同目录模块（evaluate 阶段实测 ModuleNotFoundError: cosmx_reader）
    assert "def ensure_runtime_pth(" in payload
    assert "ensure_runtime_pth(dst)" in payload and "ensure_runtime_pth(EXTRA" in payload
    assert "platform\\remote_scripts" in payload and "..\\code" in payload
    # 安装包体检走内置运行时分支，不能误报「虚拟环境未创建」
    launcher = (ROOT / "win" / "launcher.py").read_text(encoding="utf-8")
    assert 'if _bundled():\n        # 离线安装包自带 Python 运行时' in launcher
    assert "内置 Python：{BUNDLED_PY}" in launcher


def test_windowless_launcher_shortcuts_and_headless_guard() -> None:
    """快捷方式/安装后启动走 pythonw（无黑框）；启动器无控制台时有日志与弹框兜底。"""
    win = REPO / "deploy" / "windows"
    iss = (win / "MxScope.iss").read_text(encoding="utf-8-sig")
    assert 'Filename: "{app}\\runtime\\pythonw.exe"' in iss
    assert '{app}\\runtime\\pythonw.exe"; Parameters: """{app}\\platform\\win\\launcher.py"" start"' in iss
    assert 'launcher.py"" stop"' in iss
    assert 'Start_MxScope.bat"; WorkingDir' not in iss
    # 组件勾选列表已移除：只保留 full / demo 两种安装类型（无 iscustom），
    # 否则「自定义」里勾选框和全选一样，反而造成困惑
    assert 'Name: "full"' in iss and 'Name: "demo"' in iss
    assert 'Name: "custom"' not in iss and "iscustom" not in iss
    assert "AlwaysShowComponentsList=no" in iss
    en_isl = (win / "English.isl").read_text(encoding="utf-8-sig")
    zh_isl = (win / "ChineseSimplified.isl").read_text(encoding="utf-8-sig")
    assert "WizardSelectComponents=Choose Install Type" in en_isl
    assert "WizardSelectComponents=选择安装类型" in zh_isl
    assert "TypeCustom=" not in en_isl and "TypeCustom=" not in zh_isl
    # 语言选择对话框（选语言前显示）统一英文，语言列表本身含 简体中文
    for isl in (en_isl, zh_isl):
        assert "SelectLanguageTitle=Select Setup Language" in isl
        assert "SelectLanguageLabel=Select the language to use during the installation." in isl
        assert "SelectLanguageTitle=" in isl and "SelectLanguageLabel=" in isl

    launcher = (ROOT / "win" / "launcher.py").read_text(encoding="utf-8")
    for token in ("CREATE_NO_WINDOW", "_install_headless_logging", "_error_box",
                  "launcher.log", 'for key in ("api", "worker", "launcher")',
                  '"launcher": os.getpid()'):
        assert token in launcher, f"启动器缺少无窗口支持：{token}"
    # 内部探测/停止用的 console 子进程（python.exe 探测、taskkill）都必须无窗口，
    # 否则 pythonw 启动的启动器会为它们各弹一个黑框（安装后自启、托盘退出实测可见）
    assert launcher.count("creationflags=_NO_WINDOW") >= 4, "启动器有子进程未屏蔽控制台窗口"
    # 系统托盘：关闭浏览器后后台常驻，左键打开、右键菜单手动退出
    for token in ("class _TrayIcon", "Shell_NotifyIconW", "Open MxScope", "Exit MxScope",
                  "NOTIFYICONDATAW", "exit_event.is_set()", "--no-tray"):
        assert token in launcher, f"启动器缺少托盘支持：{token}"


def test_segmentation_patch_installer_is_english() -> None:
    """分割补丁安装器面向所有用户，界面文案统一英文（代码行不得残留中文）。"""
    win = REPO / "deploy" / "windows" if (REPO / "deploy" / "windows").is_dir() \
        else ROOT / "deploy" / "windows"
    iss = (win / "MxScope-SegPatch.iss").read_text(encoding="utf-8-sig")
    code_lines = "\n".join(ln for ln in iss.splitlines() if not ln.lstrip().startswith(";"))
    assert not any("\u4e00" <= ch <= "\u9fff" for ch in code_lines), "SegPatch.iss 仍有中文文案"
    assert 'MyAppName "MxScope Segmentation Patch"' in iss
    assert "Cell segmentation patch (torch CPU + Cellpose-SAM + weights)" in iss
    assert "No MxScope installation found in this folder" in iss
    assert "Full local analysis edition not detected" in iss


def test_demo_snapshot_builder_sanitizes_local_and_server_paths() -> None:
    """演示快照构建脚本：本机/服务器路径都要清成 /app，且不出现双重 /app。"""
    import importlib.util as _ilu

    script = ROOT / "scripts" / "make_demo_snapshot.py"
    spec = _ilu.spec_from_file_location("_demo_snap_probe", script)
    mod = _ilu.module_from_spec(spec)
    spec.loader.exec_module(mod)
    repo = str(mod.REPO)
    samples = [
        repo + "\\_internal\\bench\\runs\\cortex6k_full\\p1",
        repo.replace("\\", "/") + "/_internal/bench/data/raw/x",
        "/data/researcher/Project/workbuddy/cosmx/runs/breast_wtx_full_srv5/p1",
        "/data/researcher/Project/workbuddy/cosmx/data/raw/breast_wtx_full",
    ]
    for s in samples:
        out = mod.sanitize(s)
        assert out.startswith("/app/"), (s, out)
        assert "/app/app" not in out and "_internal" not in out and "/data/researcher" not in out
        assert "\\" not in out


def test_installer_demo_flag_is_derived_from_analysis_component() -> None:
    """演示标记不能是独立勾选框：全选必须等于完整版（装分析依赖、不写 demo.flag）。"""
    win = REPO / "deploy" / "windows" if (REPO / "deploy" / "windows").is_dir() \
        else ROOT / "deploy" / "windows"
    iss = (win / "MxScope.iss").read_text(encoding="utf-8-sig")
    comp_section = iss.split("[Components]", 1)[1].split("[Tasks]", 1)[0]
    assert 'Name: "demoflag"' not in comp_section, "演示标记不能作为独立组件勾选"
    assert 'Name: "core"' in comp_section and "Flags: fixed" in comp_section
    assert 'Name: "analysis"' in comp_section
    files_section = iss.split("[Files]", 1)[1].split("[Icons]", 1)[0]
    assert "demo.flag" not in files_section, "demo.flag 不能由 [Files] 无条件按组件安装"
    code = iss.split("[Code]", 1)[1]
    assert "WizardIsComponentSelected('analysis')" in code
    assert "SaveStringToFile(DemoFlag" in code and "DeleteFile(DemoFlag)" in code
    assert "Uninstallable=yes" in iss and "CreateUninstallRegKey=yes" in iss
    assert "[UninstallDelete]" in iss and "demo.flag" in iss.split("[UninstallDelete]", 1)[1]
    for name in ("English.isl", "ChineseSimplified.isl"):
        isl = (win / name).read_text(encoding="utf-8-sig")
        assert "Local analysis dependencies: scanpy" in isl or "本地分析依赖：scanpy" in isl
