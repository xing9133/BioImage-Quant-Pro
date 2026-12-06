; Engineering preview only, not a public release.
[Setup]
AppId=BioImageQuantProResearchPreview
AppName=BioImage Quant Pro Research Preview
AppVersion=0.9.0-beta
DefaultDirName={localappdata}\Programs\BioImageQuantProPreview
DefaultGroupName=BioImage Quant Pro Preview
PrivilegesRequired=lowest
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
OutputDir=..\dist-installer
OutputBaseFilename=BioImageQuantPro-Setup-Preview
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
UninstallDisplayIcon={app}\BioImageQuantPro.exe
SetupIconFile=..\app.ico
DisableProgramGroupPage=yes
[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"
[Files]
Source: "..\dist\BioImageQuantPro\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs
[Icons]
Name: "{group}\BioImage Quant Pro Preview"; Filename: "{app}\BioImageQuantPro.exe"
[Run]
Filename: "{app}\BioImageQuantPro.exe"; Description: "Launch BioImage Quant Pro"; Flags: nowait postinstall skipifsilent
