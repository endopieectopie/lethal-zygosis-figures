Add-Type -A System.IO.Compression.FileSystem
$dest = "C:\Users\dracm\Desktop\LZ_paper\LZ_figures\assets\docx_media"
if (Test-Path $dest) { Remove-Item $dest -Recurse -Force }
[IO.Compression.ZipFile]::ExtractToDirectory("C:\Users\dracm\Desktop\LZ_paper\Lethal zygosis manuscript_6.docx", $dest)
Get-ChildItem "$dest\word\media" | Select-Object Name, Length | Format-Table -AutoSize
