$word = New-Object -ComObject Word.Application
$word.Visible = $false
$doc = $word.Documents.Open("C:\Users\dracm\Desktop\LZ_paper\Lethal zygosis manuscript_6.docx", $false, $true)
$doc.SaveAs([ref]"C:\Users\dracm\Desktop\LZ_paper\LZ_figures\assets\manuscript_6.pdf", [ref]17)
$doc.Close($false)
$word.Quit()
Write-Output "done"
