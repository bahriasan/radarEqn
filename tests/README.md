# Testler

```
py -3 tests/run_tests.py              # hepsi
py -3 tests/run_tests.py window pfn   # adında bu sözcükler geçen dosyalar
```

- numpy ve matplotlib gerekir.
- Arayüz testleri pencere açar; çalışırken pencereleri kapatmayın veya üstlerini örtmeyin. Açıklama penceresi testleri gerçek fare konumuna bağlı değildir: Enter / Leave olaylarını kendileri gönderir ve programın imleç kontrolünü sabitler (o kontrol `test_popup_use` içinde verilen konumlarla ayrıca sınanır).
- Testlerin kaydettiği resimler `tests/output/` klasörüne yazılır (versiyonlanmaz).
- `audit_engine.py`: motoru programdan bağımsız yazılmış bir hesapla karşılaştırır.
- `audit_edges.py`: spektrum grafiklerini uç durumlarda (N = 1–256, PRI switcher, eclipsed, clutter, tüm zincir tipleri) sınar.
- Testler programın kendi modelini doğrular; donanım ölçümüyle karşılaştırma içermez.
