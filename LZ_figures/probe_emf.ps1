Add-Type -AssemblyName System.Drawing
foreach ($i in 1..5) {
  $emf = New-Object System.Drawing.Imaging.Metafile("C:\Users\dracm\Desktop\LZ_paper\LZ_figures\assets\docx_media\word\media\image$i.emf")
  $w = [int]($emf.Width / $emf.HorizontalResolution * 300)
  $h = [int]($emf.Height / $emf.VerticalResolution * 300)
  $bmp = New-Object System.Drawing.Bitmap($w, $h)
  $g = [System.Drawing.Graphics]::FromImage($bmp)
  $g.Clear([System.Drawing.Color]::White)
  $g.DrawImage($emf, 0, 0, $w, $h)
  $bmp.Save("C:\Users\dracm\Desktop\LZ_paper\LZ_figures\assets\docx_fig$i.png")
  Write-Output "$i : $w x $h"
  $g.Dispose(); $bmp.Dispose(); $emf.Dispose()
}
